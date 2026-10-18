#include <slim/config.h>
#include <slim/index.h>
#include <slim/labeled_graph.h>

#include <chrono>
#include <cstdlib>
#include <iostream>
#include <stdexcept>
#include <string>

namespace {

struct Options {
    std::string input_path;
    std::string output_path;
    slim::SlimConfig config;
    bool verbose = false;
};

void print_usage(const char* program) {
    std::cout << "Usage: " << program << " -i <graph> -o <index> [options]\n"
              << "  -i, --input <file>                   input data graph\n"
              << "  -o, --output <file>                  output index file\n"
              << "  -a, --alpha <value>                  label weight alpha (default 1.0)\n"
              << "  -k, --k <value>                      neighborhood radius k (default 1)\n"
              << "  --tau-scale <value>                  tau scale (default 1.0)\n"
              << "  --budget-ratio <value>               B = value * |V| (default 4.0)\n"
              << "  --neighborhood-size-limit <value>    signature size cap (default 2048)\n"
              << "  -v, --verbose                        print build details\n"
              << "  -h, --help                           show this help\n";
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
        } else if (argument == "-i" || argument == "--input") {
            options.input_path = next(argument.c_str());
        } else if (argument == "-o" || argument == "--output") {
            options.output_path = next(argument.c_str());
        } else if (argument == "-a" || argument == "--alpha") {
            options.config.alpha = std::stod(next(argument.c_str()));
        } else if (argument == "-k" || argument == "--k") {
            options.config.k = std::stoi(next(argument.c_str()));
        } else if (argument == "--tau-scale") {
            options.config.tau_scale = std::stod(next(argument.c_str()));
        } else if (argument == "--budget-ratio") {
            options.config.budget_ratio = std::stod(next(argument.c_str()));
        } else if (argument == "--neighborhood-size-limit") {
            options.config.neighborhood_size_limit =
                static_cast<std::size_t>(std::stoull(next(argument.c_str())));
        } else if (argument == "-v" || argument == "--verbose") {
            options.verbose = true;
        } else {
            throw std::runtime_error("unknown option: " + argument);
        }
    }
    if (options.input_path.empty()) {
        throw std::runtime_error("--input is required");
    }
    if (options.output_path.empty()) {
        throw std::runtime_error("--output is required");
    }
    options.config.validate();
    return options;
}

} 

int main(int argc, char** argv) {
    try {
        const Options options = parse_options(argc, argv);
        const auto start = std::chrono::steady_clock::now();
        const slim::LabeledGraph graph = slim::read_graph(options.input_path);
        const slim::SlimIndex index = slim::SlimIndex::build(graph, options.config);
        index.save(options.output_path);
        const auto end = std::chrono::steady_clock::now();
        const auto milliseconds =
            std::chrono::duration_cast<std::chrono::milliseconds>(end - start).count();
        if (options.verbose) {
            std::cout << "vertices " << graph.num_vertices() << "\n"
                      << "edges " << graph.num_edges() << "\n"
                      << "alpha " << index.alpha() << "\n"
                      << "k " << index.k() << "\n"
                      << "tau " << index.tau() << "\n"
                      << "selected_ranks "
                      << index.dominance_index().selected_ranks().size() << "\n";
        }
        std::cout << "index built in " << milliseconds << " ms\n";
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "error: " << error.what() << "\n";
        return 1;
    }
}
