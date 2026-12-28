#pragma once

#include <htslib/sam.h>

#include <cstdint>
#include <map>
#include <memory>
#include <stdexcept>
#include <string>

namespace solvus {

// SAM '*' means that the template name is not available. It supplies no link
// between different alignments. A particular record can still occur in several
// overlapping indexed queries. Every query that sees it sees exactly the same
// run of records with its start AND end, in the same order. Thus its ordinal in
// that run identifies the observation on replay, even after recompression.
class IndexedRecords {
    struct Close {
        void operator()(hts_itr_t* p) const noexcept { hts_itr_destroy(p); }
    };
    std::unique_ptr<hts_itr_t, Close> it_;
    int32_t tid_ = -1;
    hts_pos_t start_ = -1;
    std::map<hts_pos_t, uint64_t> ordinal_;

    void identify(bam1_t* record) {
        const auto& r = record->core;
        if (r.tid != tid_ || r.pos != start_) {
            tid_ = r.tid;
            start_ = r.pos;
            ordinal_.clear();
        }
        const hts_pos_t end = bam_endpos(record);
        // '@' cannot occur in a SAM QNAME. This is an internal key only; it
        // never gets written to the input. Unobserved mates stay unlinked.
        std::string key(1, '@');
        key += std::to_string(tid_);
        key += ':';
        key += std::to_string(start_);
        key += ':';
        key += std::to_string(end);
        key += ':';
        key += std::to_string(ordinal_[end]++);
        if (bam_set_qname(record, key.c_str()) != 0)
            throw std::runtime_error("cannot retain unnamed BAM observation");
    }

public:
    explicit IndexedRecords(hts_itr_t* it = nullptr) : it_(it) {}
    explicit operator bool() const noexcept { return static_cast<bool>(it_); }
    const hts_itr_t* operator->() const noexcept { return it_.get(); }
    void reset(hts_itr_t* it = nullptr) {
        it_.reset(it);
        tid_ = -1;
        start_ = -1;
        ordinal_.clear();
    }
    int next(samFile* file, bam1_t* record) {
        const int rc = sam_itr_next(file, it_.get(), record);
        if (rc >= 0) {
            const char* name = bam_get_qname(record);
            if (name[0] == '*' && name[1] == '\0') identify(record);
        }
        return rc;
    }
};

}  // namespace solvus
