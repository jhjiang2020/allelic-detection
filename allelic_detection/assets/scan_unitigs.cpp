// Match either allele's exact 31-mers in a Logan FASTA stream, for one or more sites.
//
//   scan_unitigs REF_CONTEXT_61 ALT_BASE [REF_CONTEXT_61 ALT_BASE ...] < unitigs.fa
//
// With one site the output is the original five columns. With several sites a
// leading `site` column (0-based argument-pair index) is added and a unitig gets
// one row per site it matches. Each site's probes are built exactly as for a
// single-site run, so every site's rows equal a separate single-site scan.
#include <algorithm>
#include <bitset>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

constexpr int word_length = 31;
constexpr int context_length = 2 * word_length - 1;
constexpr uint64_t mask = (uint64_t{1} << (2 * word_length)) - 1;

int base_code(char base) {
    switch (base) {
        case 'A': case 'a': return 0;
        case 'C': case 'c': return 1;
        case 'G': case 'g': return 2;
        case 'T': case 't': return 3;
        default: return -1;
    }
}

struct RollingWord {
    uint64_t forward = 0;
    uint64_t reverse = 0;
    int valid = 0;

    bool advance(char base) {
        int value = base_code(base);
        if (value < 0) {
            forward = reverse = 0;
            valid = 0;
            return false;
        }
        forward = ((forward << 2) | value) & mask;
        reverse = (reverse >> 2) | (uint64_t(3 - value) << (2 * (word_length - 1)));
        if (valid < word_length) ++valid;
        return valid == word_length;
    }

    uint64_t canonical() const {
        return std::min(forward, reverse);
    }
};

using Offsets = std::bitset<word_length>;
struct AlleleWindows {
    Offsets ref;
    Offsets alt;
};

std::unordered_map<uint64_t, AlleleWindows> make_probes(std::string context, char alt) {
    std::unordered_map<uint64_t, AlleleWindows> probes;
    for (bool alternate : {false, true}) {
        if (alternate) context[word_length - 1] = alt;
        RollingWord word;
        for (int i = 0; i < context_length; ++i) {
            if (word.advance(context[i])) {
                auto& entry = probes[word.canonical()];
                (alternate ? entry.alt : entry.ref).set(i - word_length + 1);
            }
        }
    }
    for (auto it = probes.begin(); it != probes.end();) {
        if (it->second.ref.any() && it->second.alt.any()) it = probes.erase(it);
        else ++it;
    }
    return probes;
}

void write_offsets(const Offsets& offsets) {
    const char* separator = "";
    for (int i = 0; i < word_length; ++i) {
        if (offsets.test(i)) {
            std::cout << separator << i;
            separator = ",";
        }
    }
}

int main(int argc, char** argv) {
    try {
        if (argc < 3 || argc % 2 == 0) {
            throw std::runtime_error(
                "Usage: scan_unitigs REF_CONTEXT_61 ALT_BASE [REF_CONTEXT_61 ALT_BASE ...] < unitigs.fa");
        }
        const size_t sites = (argc - 1) / 2;
        const bool multi = sites > 1;
        // A k-mer may belong to several sites when their contexts overlap; keep each site's windows apart.
        std::unordered_map<uint64_t, std::vector<std::pair<size_t, AlleleWindows>>> probes;
        std::vector<Offsets> ref_eligible(sites), alt_eligible(sites);
        for (size_t s = 0; s < sites; ++s) {
            std::string context = argv[1 + 2 * s];
            std::string alt_arg = argv[2 + 2 * s];
            if (context.size() != context_length || alt_arg.size() != 1) {
                throw std::runtime_error(
                    "Usage: scan_unitigs REF_CONTEXT_61 ALT_BASE [REF_CONTEXT_61 ALT_BASE ...] < unitigs.fa");
            }
            char alt = alt_arg[0];
            if (std::any_of(context.begin(), context.end(), [](char base) { return base_code(base) < 0; })
                    || base_code(alt) < 0 || base_code(alt) == base_code(context[word_length - 1])) {
                throw std::runtime_error("Expected A/C/G/T context and a distinct A/C/G/T alternate allele");
            }
            for (const auto& probe : make_probes(context, alt)) {
                ref_eligible[s] |= probe.second.ref;
                alt_eligible[s] |= probe.second.alt;
                probes[probe.first].emplace_back(s, probe.second);
            }
            if (ref_eligible[s].none() || alt_eligible[s].none()) {
                throw std::runtime_error("No allele-distinguishing 31-mers for at least one allele");
            }
        }
        std::ios_base::sync_with_stdio(false);
        std::cin.tie(nullptr);
        std::string line, header;
        RollingWord word;
        std::vector<AlleleWindows> hits(sites);
        bool any_hit = false;
        size_t length = 0;
        size_t records = 0;

        auto emit = [&] {
            if (!any_hit) return;
            const auto split = header.find_first_of(" \t");
            auto annotation = split == std::string::npos ? "" : header.substr(split + 1);
            std::replace(annotation.begin(), annotation.end(), '\t', ' ');
            for (size_t s = 0; s < sites; ++s) {
                if (hits[s].ref.none() && hits[s].alt.none()) continue;
                if (multi) std::cout << s << '\t';
                std::cout << header.substr(0, split) << '\t' << length << '\t' << annotation << '\t';
                write_offsets(hits[s].ref);
                std::cout << '\t';
                write_offsets(hits[s].alt);
                std::cout << '\n';
            }
        };

        if (multi) std::cout << "site\t";
        std::cout << "unitig\tlength\tabundance_annotation\tref_windows\talt_windows\n";
        while (std::getline(std::cin, line)) {
            if (!line.empty() && line.back() == '\r') line.pop_back();
            if (line.empty()) continue;
            if (line.front() == '>') {
                if (!header.empty() && length == 0) throw std::runtime_error("Empty FASTA record");
                emit();
                header = line.substr(1);
                if (header.empty()) throw std::runtime_error("Missing FASTA label");
                ++records;
                if (any_hit) std::fill(hits.begin(), hits.end(), AlleleWindows{});
                any_hit = false;
                word = RollingWord{};
                length = 0;
                continue;
            }
            if (header.empty()) throw std::runtime_error("Expected FASTA header before sequence");
            length += line.size();
            for (char base : line) {
                if (!word.advance(base)) continue;
                auto found = probes.find(word.canonical());
                if (found != probes.end()) {
                    for (const auto& entry : found->second) {
                        hits[entry.first].ref |= entry.second.ref;
                        hits[entry.first].alt |= entry.second.alt;
                    }
                    any_hit = true;
                }
            }
        }
        if (std::cin.bad() || !records || !length) throw std::runtime_error("Incomplete or empty FASTA input");
        emit();
        std::cerr << "unitigs=" << records;
        if (multi) {
            std::cerr << " sites=" << sites << '\n';
            for (size_t s = 0; s < sites; ++s) {
                std::cerr << "site=" << s << " ref_eligible_windows=" << ref_eligible[s].count()
                          << " alt_eligible_windows=" << alt_eligible[s].count() << '\n';
            }
        } else {
            std::cerr << " ref_eligible_windows=" << ref_eligible[0].count()
                      << " alt_eligible_windows=" << alt_eligible[0].count() << '\n';
        }
        return 0;
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 2;
    }
}
