// Exact test for nonzero prime-length Paley margins. See FLAT.md, Section 5.
#include <algorithm>
#include <array>
#include <bit>
#include <charconv>
#include <cstdint>
#include <iostream>
#include <string_view>
#include <vector>

using Mask = std::uint32_t;
constexpr int max_prime = 31;
using Counts = std::array<int, (max_prime - 1) / 2>;

struct Search {
    const int p, scale;
    const Mask all;
    std::vector<int> squares;
    std::array<Mask, max_prime> incoming{};
    std::vector<std::uint8_t> minimum;
    std::array<int, max_prime> order{};
    std::uint64_t nodes = 0;

    Search(int prime, int c)
        : p(prime), scale(c), all((Mask{1} << p) - 1),
          minimum(Mask{1} << (p - 2)) {
        std::vector<bool> is_square(p);
        for (int x = 1; x < p; ++x) is_square[x * x % p] = true;
        for (int q = 1; q < p; ++q) {
            if (!is_square[q]) continue;
            squares.push_back(q);
            for (int v = 0; v < p; ++v) incoming[v] |= Mask{1} << ((v + p - q) % p);
        }
    }

    // Subset bit i denotes vertex i+2. Placing v first reverses exactly
    // the arcs pointing into it from vertices still in the subset.
    void compute_minimum() {
        for (Mask subset = 1; subset < minimum.size(); ++subset) {
            int best = 255;
            for (Mask choices = subset; choices; choices &= choices - 1) {
                const int i = std::countr_zero(choices);
                const Mask rest = subset ^ (Mask{1} << i);
                const int cost = minimum[rest] + std::popcount(rest & (incoming[i + 2] >> 2));
                best = std::min(best, cost);
            }
            // On at most 29 vertices, an order or its reverse has at most 203 backward arcs.
            minimum[subset] = static_cast<std::uint8_t>(best);
        }
    }

    bool extend(Mask remaining, int depth, int backward_budget,
                const Counts& rises_left, const Counts& falls_left) {
        ++nodes;
        if (!remaining) {
            return std::all_of(rises_left.begin(), rises_left.end(), [](int x) { return x == 0; })
                && std::all_of(falls_left.begin(), falls_left.end(), [](int x) { return x == 0; });
        }
        Mask choices = remaining;
        if (depth == 0) choices = 3;
        if (depth == 1) choices &= 3;
        for (; choices; choices &= choices - 1) {
            const int v = std::countr_zero(choices);
            const Mask rest = remaining ^ (Mask{1} << v);
            const int budget = backward_budget - std::popcount(rest & incoming[v]);
            if (depth >= 1 && budget < minimum[rest >> 2]) continue;
            Counts up = rises_left, down = falls_left;
            bool fits = true;
            for (std::size_t i = 0; i < squares.size(); ++i) {
                const int q = squares[i];
                up[i] -= (rest >> ((v + q) % p)) & 1;
                down[i] -= (rest >> ((v + p - q) % p)) & 1;
                if (up[i] < 0 || down[i] < 0) {
                    fits = false;
                    break;
                }
            }
            if (fits) {
                order[depth] = v;
                if (extend(rest, depth + 1, budget, up, down)) return true;
            }
        }
        return false;
    }

    bool run() {
        compute_minimum();
        Counts up{}, down{};
        for (std::size_t i = 0; i < squares.size(); ++i) {
            up[i] = (p + scale) / 2;
            down[i] = (p - scale) / 2;
        }
        return extend(all, 0, static_cast<int>(squares.size()) * (p - scale) / 2, up, down);
    }
};

bool parse_integer(std::string_view text, int& n) {
    const char* end = text.data() + text.size();
    const auto result = std::from_chars(text.data(), end, n);
    return result.ec == std::errc{} && result.ptr == end;
}

int main(int argc, char** argv) {
    if (argc < 3 || argc > 4) {
        std::cerr << "usage: verify_scale_search PRIME POSITIVE_ODD_SCALE [SAT|UNSAT]\n";
        return 2;
    }
    const std::string_view expected = argc == 4 ? argv[3] : "";
    if (argc == 4 && expected != "SAT" && expected != "UNSAT") return 2;
    const std::array<int, 6> primes{3, 7, 11, 19, 23, 31};
    int p, c;
    if (!parse_integer(argv[1], p) || !parse_integer(argv[2], c)
        || std::find(primes.begin(), primes.end(), p) == primes.end()
        || c < 1 || c > p - 2 || c % 2 == 0) return 2;
    Search search(p, c);
    const bool found = search.run();
    const std::string_view outcome = found ? "SAT" : "UNSAT";
    // The first two positions cost p-2 backward arcs for (0,1) and p-1 for (1,0).
    const int optimum_backwards = p - 2 + search.minimum.back();
    const int excess = p * (p - 1) / 2 - 2 * optimum_backwards;
    std::cout << outcome << " p=" << p << " scale=" << c << " F=" << excess
              << " nodes=" << search.nodes << '\n';
    if (found) {
        std::vector<int> ranks(p);
        for (int i = 0; i < p; ++i) ranks[search.order[i]] = i;
        for (int q : search.squares) {
            int margin = 0;
            for (int j = 0; j < p; ++j) margin += ranks[(j + q) % p] > ranks[j] ? 1 : -1;
            if (margin != c) return 1;
        }
        for (int x : ranks) std::cout << x << ' ';
        std::cout << '\n';
    }
    return expected.empty() || expected == outcome ? 0 : 1;
}
