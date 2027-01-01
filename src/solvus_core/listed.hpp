#pragma once
// How much of what a person inherited a list of known germline variants lacks, told by the sample itself. Where there is no normal,
// an allele that looks inherited and is not on the list is either one that the list lacks or a new one
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <vector>

namespace solvus {

// How likely an inherited allele shows x molecules with it and y without, against the likeliest share. mu: the larger share of a
// heterozygous one, e: the chance of an error; where a copy is lost, no allele is on half of the molecules
struct AsInherited {
    double het = 0, hom = 0;
};
inline AsInherited as_inherited(double x, double y, double mu, double e, bool lost) {
    const double n = x + y;
    if (!(n > 0)) return {};
    const double best = (x > 0 ? x * std::log(x / n) : 0) + (y > 0 ? y * std::log(y / n) : 0),
                 one = x * std::log(mu) + y * std::log1p(-mu), other = x * std::log1p(-mu) + y * std::log(mu);
    return {lost ? 0.0 : std::exp(std::max(one, other) - best), std::exp(x * std::log1p(-e) + y * std::log(e) - best)};
}

class Listed {
  public:
    struct Share {
        double lacks_het = 1, lacks_hom = 1;  // share of the inherited alleles that the list lacks

        // What an unlisted allele teaches about new ones, besides how likely it is one: as much as the list can be trusted with one like it
        double surely_new(const AsInherited& a, bool lost) const {
            return 1 - std::max(lacks_het * a.het, (lost ? lacks_hom : 1.0) * a.hom);
        }
    };
    // place: grows along the genome
    void add(int64_t place, const AsInherited& a, bool lost, bool listed) {
        one_.push_back({place, std::max(a.het, a.hom), a.hom > a.het ? 1 + lost : 0, listed});
    }
    // A list lacks little of most of the genome and most of some regions, such as those where reads of it are hard to place. The
    // homozygous alleles nearest to a place tell in which it is, and all homozygous ones with such neighbours what share is lacking
    void settle() {
        std::sort(one_.begin(), one_.end(), [](const One& a, const One& b) { return a.place < b.place; });
        for (const One& x : one_)
            if (x.kind == 1) at_.push_back(x.place), lacking_.push_back(lacking_.back() + !x.listed);
        Seen all;
        std::array<Seen, kNear + 1> seen{};  // of the places with so many unlisted homozygous alleles near
        for (const One& x : one_) {
            all.n[x.kind][x.listed] += x.weight;
            seen[near(x.place, x.kind == 1)].n[x.kind][x.listed] += x.weight;
        }
        one_.clear();
        // A homozygous allele is no new one: these tell the share that the list lacks. Before any is seen, it lacks at most what it
        // does not name of all that look heterozygous, and anything up to that is as likely. Where none is listed, there is no list:
        // all may be inherited
        if (all.n[0][1] + all.n[1][1] + all.n[2][1] <= 0) return;
        overall = share_of(all, .5 * (all.n[0][0] + .5) / (all.n[0][0] + all.n[0][1] + 1));
        for (size_t i = 0; i <= kNear; ++i) by_near_[i] = share_of(seen[i], overall.lacks_hom);
    }
    const Share& at(int64_t place) const { return by_near_[near(place, false)]; }
    Share overall;

  private:
    static constexpr size_t kNear = 8;
    struct One {
        int64_t place;
        double weight;
        int kind;  // heterozygous, homozygous, on all molecules where a copy is lost
        bool listed;
    };
    struct Seen {
        double n[3][2] = {};  // of each kind; unlisted, listed
    };
    static Share share_of(const Seen& seen, double at_first) {
        const auto& n = seen.n;
        Share s;
        const double odds = (n[1][0] + at_first) / (n[1][1] + 1 - at_first);
        const double het = std::min(n[0][0], odds * (n[0][1] + .5));
        s.lacks_het = std::clamp((het + .5) / (het + n[0][1] + 1), 1e-4, 1.0);
        s.lacks_hom = std::clamp((n[1][0] + at_first) / (n[1][0] + n[1][1] + 1), 1e-4, 1.0);
        return s;
    }
    // How many of the kNear homozygous alleles around a place are unlisted, half of them on either side; not itself, if it is one
    size_t near(int64_t place, bool itself) const {
        const auto i = static_cast<size_t>(std::lower_bound(at_.begin(), at_.end(), place) - at_.begin());
        const size_t behind = i + itself, from = i - std::min(i, kNear / 2), to = std::min(at_.size(), behind + kNear / 2);
        return static_cast<size_t>(lacking_[i] - lacking_[from] + lacking_[to] - lacking_[behind]);
    }
    std::vector<One> one_;
    std::vector<int64_t> at_;             // homozygous alleles
    std::vector<int> lacking_ = {0};      // how many of those before each are unlisted
    std::array<Share, kNear + 1> by_near_{};
};

}  // namespace solvus
