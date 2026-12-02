// Exact scans of survivor gaps and interval counts. Build with clang++ -O3 -std=c++17.
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

using Integer = std::uint64_t;

Integer power(Integer base, unsigned exponent) {
    Integer result = 1;
    while (exponent--) result *= base;
    return result;
}

unsigned bit_width(Integer value) {
    unsigned width = 0;
    while (value) {
        ++width;
        value >>= 1;
    }
    return width;
}

bool survives(Integer seed, unsigned depth) {
    while (depth--) {
        if (seed % 3 == 1) return false;
        seed = (4 * seed + 2) / 3;
    }
    return true;
}

struct Prefix {
    Integer seed_period;
    Integer image_step;
    Integer tail_period;
    unsigned seed_bits;
    std::vector<Integer> entries;
};

// Each entry packs the seed and its image modulo 3^tail. Numeric order of
// seeds is determined by insertion order, with the high ternary digit outermost.
Prefix make_prefix(unsigned depth, unsigned tail) {
    Prefix p{1, 1, power(3, depth + tail), 0, {0}};
    while (depth--) {
        const Integer next_period = 3 * p.seed_period;
        const Integer next_tail_period = p.tail_period / 3;
        const unsigned next_bits = bit_width(next_period - 1);
        const Integer mask = (Integer(1) << p.seed_bits) - 1;
        std::vector<Integer> next;
        next.reserve(2 * p.entries.size());
        for (Integer digit = 0; digit < 3; ++digit) {
            const Integer shift = (digit * p.image_step) % p.tail_period;
            const Integer seed_shift = digit * p.seed_period;
            for (Integer entry : p.entries) {
                Integer image = (entry >> p.seed_bits) + shift;
                if (image >= p.tail_period) image -= p.tail_period;
                if (image % 3 == 1) continue;
                Integer next_image = ((4 * image + 2) / 3) % next_tail_period;
                const Integer seed = (entry & mask) + seed_shift;
                next.push_back((next_image << next_bits) | seed);
            }
        }
        if (next.size() != 2 * p.entries.size()) throw std::logic_error("invalid prefix count");
        p.entries = std::move(next);
        p.seed_period = next_period;
        p.image_step *= 4;
        p.tail_period = next_tail_period;
        p.seed_bits = next_bits;
    }
    return p;
}

struct Cycle {
    const Prefix& prefix;
    const std::vector<std::uint8_t>& accepted;
    Integer rank = 0;
    Integer chunk = 0;
    std::size_t index = 0;
    Integer residue = 0;

    void read() {
        const std::size_t count = prefix.entries.size();
        const Integer mask = (Integer(1) << prefix.seed_bits) - 1;
        for (;;) {
            const auto *row = accepted.data() + (chunk % prefix.tail_period) * prefix.tail_period;
            while (index < count) {
                const Integer entry = prefix.entries[index++];
                if (row[entry >> prefix.seed_bits]) {
                    residue = chunk * prefix.seed_period + (entry & mask);
                    return;
                }
            }
            ++chunk;
            index = 0;
        }
    }

    void advance() {
        ++rank;
        read();
    }
};

void scan(unsigned depth, unsigned width_exp, unsigned tail) {
    if (depth > 29 || width_exp >= depth || tail > 7 || tail > depth)
        throw std::invalid_argument("require width exponent < depth <= 29 and tail <= min(depth,7)");
    const Prefix p = make_prefix(depth - tail, tail);
    std::vector<std::uint8_t> accepted(p.tail_period * p.tail_period);
    for (Integer k = 0; k < p.tail_period; ++k) {
        const Integer shift = (k * p.image_step) % p.tail_period;
        for (Integer b = 0; b < p.tail_period; ++b)
            accepted[k * p.tail_period + b] = survives((b + shift) % p.tail_period, tail);
    }
    const Integer count = Integer(1) << depth;
    const Integer period = p.seed_period * p.tail_period;
    const Integer width = power(3, width_exp);
    Cycle left{p, accepted}, right{p, accepted};
    left.read();
    right.read();
    Integer min_count = count, max_count = 0, min_start = 0, max_start = 0;
    Integer max_gap = 0, gap_left = 0;
    while (left.rank < count) {
        const Integer start = left.residue;
        while (right.residue < start + width) right.advance();
        // A maximum can start at a survivor; a minimum can start just after one.
        const Integer inside = right.rank - left.rank;
        const Integer after = inside - 1 + (right.residue == start + width);
        if (inside > max_count) { max_count = inside; max_start = start; }
        if (after < min_count) { min_count = after; min_start = (start + 1) % period; }
        left.advance();
        const Integer gap = left.residue - start;
        if (gap > max_gap) { max_gap = gap; gap_left = start; }
    }
    if (left.residue != period) throw std::logic_error("incorrect number of residues in cycle");
    std::cout << depth << ' ' << width_exp << ' ' << max_gap << ' ' << gap_left << ' '
              << min_count << ' ' << min_start << ' ' << max_count << ' ' << max_start << '\n';
}

// Group initial survivors by the trajectory after their first r steps.
void branches(unsigned n, unsigned r, unsigned extra, Integer offset) {
    if (!r || r > 5 || r >= n || !extra || extra > 5 || n > 26)
        throw std::invalid_argument("require 1<=r<=5, r<n<=26 and 1<=extra<=5");
    const unsigned s = n - r;
    const Integer q = power(3, extra), m = power(4, r), branch_size = power(2, r);
    const Integer width = power(3, n), first_period = power(3, r);
    if (offset >= width * q) throw std::invalid_argument("offset must be less than 3^(n+extra)");
    const Prefix p = make_prefix(s, extra);
    const Integer mask = (Integer(1) << p.seed_bits) - 1;
    const Integer base_chunk = m * offset / width;
    const Integer remainder = m * offset % width;
    std::vector<Integer> parent_types(2 * m * q, 0);
    for (Integer entry : p.entries) {
        const Integer seed = entry & mask;
        // In the image interval the high-index range for this seed is
        // [ceil((4^r*offset-3^r*seed)/3^n), that same number+4^r).
        const Integer advanced = first_period * seed < remainder;
        ++parent_types[(advanced * m + seed % m) * q + (entry >> p.seed_bits)];
    }
    std::vector<Integer> allowed, full(q, 0), empty(q, 0), total(q, 0);
    // T^r maps surviving residues in [0,3^r) to allowed reverse residues in [0,4^r).
    for (Integer seed = 0; seed < power(3, r); ++seed) {
        if (!survives(seed, r)) continue;
        Integer image = seed;
        for (unsigned j = 0; j < r; ++j) image = (4 * image + 2) / 3;
        allowed.push_back(image);
    }
    std::vector<std::uint8_t> in_reverse_set(m, 0);
    for (Integer x : allowed) in_reverse_set[x] = 1;
    for (Integer type = 0; type < 2 * m; ++type) {
        const Integer a = type % m;
        const Integer first_chunk = base_chunk + type / m;
        for (Integer b = 0; b < q; ++b) {
            const Integer number = parent_types[type*q+b];
            if (!number) continue;
            for (Integer phase = 0; phase < q; ++phase) {
                Integer kept = 0;
                for (Integer k = first_chunk; k < first_chunk + m; ++k) {
                    if (!in_reverse_set[(a + p.seed_period * k) % m]) continue;
                    if (survives((b + p.image_step * k + phase) % q, extra)) ++kept;
                }
                total[phase] += kept * number;
                if (!kept) empty[phase] += number;
                if (kept == branch_size) full[phase] += number;
            }
        }
    }
    std::cout << "parents=" << p.entries.size() << " canonical_parents="
              << parent_types[0] + parent_types[m*q] << '\n';
    for (Integer phase = 0; phase < q; ++phase)
        std::cout << phase << ' ' << total[phase] << ' ' << full[phase] << ' ' << empty[phase] << '\n';
}

int main(int argc, char **argv) {
    try {
        if (argc < 5 || argc > 6)
            throw std::invalid_argument("expected scan L n tail or branches n r extra [offset]");
        auto integer_arg = [](const char *s) {
            const std::string input(s);
            if (input.empty() || input.find_first_not_of("0123456789") != std::string::npos)
                throw std::invalid_argument("expected a nonnegative integer");
            return static_cast<Integer>(std::stoull(input));
        };
        auto arg = [&](const char *s) {
            const auto value = integer_arg(s);
            if (value > 100) throw std::invalid_argument("argument too large");
            return static_cast<unsigned>(value);
        };
        const std::string mode(argv[1]);
        if (mode == "scan" && argc == 5) scan(arg(argv[2]), arg(argv[3]), arg(argv[4]));
        else if (mode == "branches")
            branches(arg(argv[2]), arg(argv[3]), arg(argv[4]), argc == 6 ? integer_arg(argv[5]) : 0);
        else throw std::invalid_argument("unknown mode");
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
