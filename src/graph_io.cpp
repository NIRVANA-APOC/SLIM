#include <slim/labeled_graph.h>

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <limits>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace slim {
namespace {

bool is_field_separator(char c) {
    return c == ' ' || c == '\t' || c == '\r' || c == '\f' || c == '\v';
}

class ChipTokenizer {
public:
    ChipTokenizer(const char* data, std::size_t size)
        : cursor_(data), end_(data + size) {}

    bool next_record() {
        while (cursor_ < end_) {
            while (cursor_ < end_ && *cursor_ != '\n' && is_field_separator(*cursor_)) {
                ++cursor_;
            }
            if (cursor_ < end_ && *cursor_ == '\n') {
                ++cursor_;
                continue;
            }
            if (cursor_ >= end_) {
                break;
            }
            if (*cursor_ == '#') {
                skip_line();
                continue;
            }
            return true;
        }
        return false;
    }

    bool next_field(const char*& begin, const char*& finish) {
        while (cursor_ < end_ && *cursor_ != '\n' && is_field_separator(*cursor_)) {
            ++cursor_;
        }
        if (cursor_ >= end_ || *cursor_ == '\n') {
            return false;
        }
        if (*cursor_ == '#') {
            skip_line();
            return false;
        }
        begin = cursor_;
        while (cursor_ < end_ && *cursor_ != '\n' && !is_field_separator(*cursor_)) {
            ++cursor_;
        }
        finish = cursor_;
        return true;
    }

    void skip_line() {
        while (cursor_ < end_ && *cursor_ != '\n') {
            ++cursor_;
        }
    }

private:
    const char* cursor_;
    const char* end_;
};

bool parse_unsigned(const char* begin, const char* finish, std::uint64_t& value) {
    if (begin == finish) {
        return false;
    }
    const std::uint64_t max_value = std::numeric_limits<std::uint64_t>::max();
    std::uint64_t accumulated = 0;
    for (const char* p = begin; p != finish; ++p) {
        const unsigned char c = static_cast<unsigned char>(*p);
        if (c < '0' || c > '9') {
            return false;
        }
        const std::uint64_t digit = static_cast<std::uint64_t>(c - '0');
        if (accumulated > (max_value - digit) / 10) {
            return false;
        }
        accumulated = accumulated * 10 + digit;
    }
    value = accumulated;
    return true;
}

bool parse_vertex_id(const char* begin, const char* finish, VertexId& vertex) {
    std::uint64_t value = 0;
    if (!parse_unsigned(begin, finish, value) ||
        value > static_cast<std::uint64_t>(std::numeric_limits<VertexId>::max())) {
        return false;
    }
    vertex = static_cast<VertexId>(value);
    return true;
}

bool parse_label_value(const char* begin, const char* finish, Label& label) {
    if (begin != finish && (*begin == 'L' || *begin == 'l')) {
        ++begin;
    }
    std::uint64_t value = 0;
    if (!parse_unsigned(begin, finish, value) ||
        value > static_cast<std::uint64_t>(std::numeric_limits<Label>::max())) {
        return false;
    }
    label = static_cast<Label>(value);
    return true;
}

std::string read_whole_file(const std::string& path) {
    std::FILE* file = std::fopen(path.c_str(), "rb");
    if (file == nullptr) {
        throw std::runtime_error("cannot open graph file: " + path);
    }
    std::string buffer;
    if (std::fseek(file, 0, SEEK_END) == 0) {
        const long length = std::ftell(file);
        if (length > 0) {
            buffer.reserve(static_cast<std::size_t>(length));
        }
        std::fseek(file, 0, SEEK_SET);
    }
    char chunk[1 << 20];
    std::size_t got = 0;
    while ((got = std::fread(chunk, 1, sizeof(chunk), file)) > 0) {
        buffer.append(chunk, got);
    }
    const bool failed = std::ferror(file) != 0;
    std::fclose(file);
    if (failed) {
        throw std::runtime_error("failed to read graph file: " + path);
    }
    return buffer;
}

}

LabeledGraph read_graph(const std::string& path) {
    const std::string buffer = read_whole_file(path);
    ChipTokenizer tokenizer(buffer.data(), buffer.size());

    std::vector<std::pair<VertexId, VertexId>> edges;
    std::vector<Label> labels;
    bool header_seen = false;
    std::size_t declared_vertices = 0;
    bool any_vertex_seen = false;
    VertexId max_vertex = 0;

    const char* fields[4] = {nullptr, nullptr, nullptr, nullptr};
    const char* field_ends[4] = {nullptr, nullptr, nullptr, nullptr};

    while (tokenizer.next_record()) {
        std::size_t count = 0;
        while (count < 4 && tokenizer.next_field(fields[count], field_ends[count])) {
            ++count;
        }
        if (count == 0) {
            continue;
        }
        const std::size_t type_length =
            static_cast<std::size_t>(field_ends[0] - fields[0]);
        if (type_length == 1 && fields[0][0] == 't') {
            if (count < 3) {
                throw std::runtime_error("malformed graph header in " + path);
            }
            std::uint64_t num_vertices = 0;
            if (!parse_unsigned(fields[2], field_ends[2], num_vertices)) {
                throw std::runtime_error("malformed graph header in " + path);
            }
            if (num_vertices >
                static_cast<std::uint64_t>(std::numeric_limits<VertexId>::max()) + 1) {
                throw std::runtime_error("vertex count exceeds supported range in " + path);
            }
            if (any_vertex_seen && static_cast<std::uint64_t>(max_vertex) >= num_vertices) {
                throw std::runtime_error("vertex id out of range in " + path);
            }
            std::uint64_t declared_edges = 0;
            if (count >= 4) {
                if (!parse_unsigned(fields[3], field_ends[3], declared_edges)) {
                    throw std::runtime_error("malformed graph header in " + path);
                }
            }
            header_seen = true;
            declared_vertices = static_cast<std::size_t>(num_vertices);
            labels.resize(declared_vertices, Label{0});
            if (declared_edges > 0) {
                const std::uint64_t capacity =
                    static_cast<std::uint64_t>(buffer.size() / 6) + 16;
                const std::uint64_t reserved =
                    declared_edges < capacity ? declared_edges : capacity;
                edges.reserve(static_cast<std::size_t>(reserved));
            }
            tokenizer.skip_line();
            continue;
        }
        if (type_length == 1 && fields[0][0] == 'v') {
            if (count < 3) {
                throw std::runtime_error("malformed vertex line in " + path);
            }
            VertexId vertex = 0;
            Label label = 0;
            if (!parse_vertex_id(fields[1], field_ends[1], vertex) ||
                !parse_label_value(fields[2], field_ends[2], label)) {
                throw std::runtime_error("malformed vertex line in " + path);
            }
            if (header_seen) {
                if (vertex >= declared_vertices) {
                    throw std::runtime_error("vertex id out of range in " + path);
                }
            } else if (labels.size() <= vertex) {
                labels.resize(static_cast<std::size_t>(vertex) + 1, Label{0});
            }
            labels[vertex] = label;
            if (!any_vertex_seen || vertex > max_vertex) {
                max_vertex = vertex;
                any_vertex_seen = true;
            }
            tokenizer.skip_line();
            continue;
        }
        if (type_length == 1 && fields[0][0] == 'e') {
            if (count < 3) {
                throw std::runtime_error("malformed edge line in " + path);
            }
            VertexId u = 0;
            VertexId v = 0;
            if (!parse_vertex_id(fields[1], field_ends[1], u) ||
                !parse_vertex_id(fields[2], field_ends[2], v)) {
                throw std::runtime_error("malformed edge line in " + path);
            }
            if (u == v) {
                throw std::runtime_error("self-loop is not allowed: " + std::to_string(u));
            }
            if (header_seen) {
                if (u >= declared_vertices || v >= declared_vertices) {
                    throw std::runtime_error("edge endpoint is out of range in " + path);
                }
            } else {
                const std::size_t needed =
                    static_cast<std::size_t>(u > v ? u : v) + 1;
                if (labels.size() < needed) {
                    labels.resize(needed, Label{0});
                }
            }
            edges.emplace_back(u, v);
            if (!any_vertex_seen || u > max_vertex) {
                max_vertex = u;
                any_vertex_seen = true;
            }
            if (v > max_vertex) {
                max_vertex = v;
                any_vertex_seen = true;
            }
            tokenizer.skip_line();
            continue;
        }
        throw std::runtime_error("unknown record type in " + path);
    }

    std::size_t num_vertices = 0;
    if (header_seen) {
        num_vertices = declared_vertices;
    } else if (any_vertex_seen) {
        num_vertices = static_cast<std::size_t>(max_vertex) + 1;
    }
    if (labels.size() < num_vertices) {
        labels.resize(num_vertices, Label{0});
    } else if (labels.size() > num_vertices) {
        labels.resize(num_vertices);
    }
    return LabeledGraph(num_vertices, edges, labels);
}

}
