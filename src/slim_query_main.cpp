#include <slim/index.h>
#include <slim/labeled_graph.h>
#include <slim/matcher.h>

#include <cstdlib>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

struct Options {
    std::string index_path;
    std::string data_path;
    std::string query_path;
    std::string query_list_path;
    std::string output_csv_path;
    std::size_t limit = 0;
    slim::VerifierBackend backend = slim::VerifierBackend::Ive;
    bool metrics = false;
    bool verbose = false;
};

void print_usage(const char* program) {
    std::cout << "Usage: " << program << " -i <index> -d <graph> (-q <query> | --query-list <file>) [options]\n"
              << "  -i, --index <file>          SLIM index file\n"
              << "  -d, --data <file>           data graph file\n"
              << "  -q, --query <file>          single query graph\n"
              << "  --query-list <file>         file with one query path per line\n"
              << "  -l, --limit <value>         stop after this many matches, 0 = all (default 0)\n"
              << "  --verifier <ive|lftj|veq>   exact enumeration backend (default ive)\n"
              << "  --metrics                   print metrics CSV to stdout\n"
              << "  --output-csv <file>         write metrics CSV to a file\n"
              << "  -v, --verbose               print loader details\n"
              << "  -h, --help                  show this help\n";
}

Options parse_options(int argc, char** argv) {
    Options options;
    for (int i = 1; i < argc; ++i) {
        const std::string argument = argv[i];
        auto next = [&](const char* name) -> std::string {
            if (i + 1 >= argc) {
                throw std::runtime_error(std::string("missing value for ") + name);
            }
            return argv[++i];
        };
        if (argument == "-h" || argument == "--help") {
            print_usage(argv[0]);
            std::exit(0);
        } else if (argument == "-i" || argument == "--index") {
            options.index_path = next(argument.c_str());
        } else if (argument == "-d" || argument == "--data") {
            options.data_path = next(argument.c_str());
        } else if (argument == "-q" || argument == "--query") {
            options.query_path = next(argument.c_str());
        } else if (argument == "--query-list") {
            options.query_list_path = next(argument.c_str());
        } else if (argument == "-l" || argument == "--limit") {
            options.limit = static_cast<std::size_t>(std::stoull(next(argument.c_str())));
        } else if (argument == "--verifier") {
            const std::string value = next(argument.c_str());
            if (value == "ive") {
                options.backend = slim::VerifierBackend::Ive;
            } else if (value == "lftj") {
                options.backend = slim::VerifierBackend::Lftj;
            } else if (value == "veq") {
                options.backend = slim::VerifierBackend::Veq;
            } else {
                throw std::runtime_error("invalid --verifier value: " + value);
            }
        } else if (argument == "--metrics") {
            options.metrics = true;
        } else if (argument == "--output-csv") {
            options.output_csv_path = next(argument.c_str());
            options.metrics = true;
        } else if (argument == "-v" || argument == "--verbose") {
            options.verbose = true;
        } else {
            throw std::runtime_error("unknown option: " + argument);
        }
    }
    if (options.index_path.empty()) {
        throw std::runtime_error("--index is required");
    }
    if (options.data_path.empty()) {
        throw std::runtime_error("--data is required");
    }
    if (options.query_path.empty() == options.query_list_path.empty()) {
        throw std::runtime_error("exactly one of --query and --query-list is required");
    }
    return options;
}

const char* kCsvHeader =
    "query_path,T_total_us,T_sig_us,T_filter_us,T_enum_us,T_propagation_us,T_adjacency_us,T_enumeration_us,C_after_filter,"
    "C_after_propagation,match_count,early_stopped,full_dominance_checks";

void write_csv_row(std::ostream& out, const std::string& query_path,
                   const slim::QueryStats& stats) {
    out << query_path << ',' << stats.T_total_us << ',' << stats.T_sig_us << ','
        << stats.T_filter_us << ',' << stats.T_enum_us << ',' << stats.T_propagation_us << ','
        << stats.T_adjacency_us << ',' << stats.T_enumeration_us << ',' << stats.C_after_filter << ','
        << stats.C_after_propagation << ',' << stats.match_count << ','
        << (stats.early_stopped ? 1 : 0) << ',' << stats.full_dominance_checks << '\n';
}

std::vector<std::string> read_query_list(const std::string& path) {
    std::ifstream in(path);
    if (!in) {
        throw std::runtime_error("cannot open query list: " + path);
    }
    std::vector<std::string> queries;
    std::string line;
    while (std::getline(in, line)) {
        if (line.empty() || line[0] == '#') {
            continue;
        }
        queries.push_back(line);
    }
    return queries;
}

} 

int main(int argc, char** argv) {
    try {
        const Options options = parse_options(argc, argv);
        const slim::LabeledGraph data_graph = slim::read_graph(options.data_path);
        const slim::SlimIndex index = slim::SlimIndex::load(options.index_path);
        if (index.num_vertices() != data_graph.num_vertices() ||
            index.num_edges() != data_graph.num_edges() ||
            index.data_fingerprint() != slim::graph_fingerprint(data_graph)) {
            throw std::runtime_error("index does not match the data graph");
        }
        if (options.verbose) {
            std::cout << "vertices " << data_graph.num_vertices() << "\n"
                      << "edges " << data_graph.num_edges() << "\n"
                      << "selected_ranks "
                      << index.dominance_index().selected_ranks().size() << "\n";
        }
        std::vector<std::string> queries;
        if (!options.query_path.empty()) {
            queries.push_back(options.query_path);
        } else {
            queries = read_query_list(options.query_list_path);
        }
        std::ofstream csv_file;
        if (!options.output_csv_path.empty()) {
            csv_file.open(options.output_csv_path);
            if (!csv_file) {
                throw std::runtime_error("cannot open output csv: " + options.output_csv_path);
            }
            csv_file << kCsvHeader << '\n';
        }
        if (options.metrics) {
            std::cout << kCsvHeader << '\n';
        }
        slim::SlimMatcher matcher(index, data_graph, options.backend);
        for (const std::string& query_path : queries) {
            const slim::LabeledGraph query_graph = slim::read_graph(query_path);
            const slim::QueryStats stats = matcher.match(query_graph, options.limit);
            if (options.metrics) {
                write_csv_row(std::cout, query_path, stats);
            }
            if (csv_file.is_open()) {
                write_csv_row(csv_file, query_path, stats);
            }
            if (!options.metrics && csv_file.is_open() == false) {
                std::cout << "matches " << stats.match_count << "\n";
            }
        }
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "error: " << error.what() << "\n";
        return 1;
    }
}
