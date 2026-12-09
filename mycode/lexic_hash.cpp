#include <bits/stdc++.h>
#include <omp.h> // OpenMP
#include <zlib.h> // reads plain and gzip-compressed FASTA or FASTQ (link with -lz)
// #include <seqan3/io/sequence_file/input.hpp>

using namespace std;
int min_k = 14;
int max_k = 32;

int n_hash = 500;
int n_cpu = 4;
int SKETCH_IMPL = 0; // 0 = reference (get_candidate_locs), 1 = fast (get_candidate_locs_fast, batch 32), 2 = bitmap, 3 = sa (batch 38); same sketches, see tests/test_sketch_impl.*
int MIN_K = 14;
int MAX_K = 32;
bool RC = true;
vector<vector<int>> shared_masks;
unordered_map<char, int> BASE_TO_INT = {
    {'A', 0}, {'T', 1}, {'G', 2}, {'C', 3}, {'a', 0}, {'t', 1}, {'g', 2}, {'c', 3}};

// Read-only lookup table used while sketching: A=0, T=1, G=2, C=3 (either case), -1 for
// any other byte. Unlike BASE_TO_INT[...] (operator[] inserts missing keys), this never
// writes, so it is safe to use from several OpenMP threads at once.
static const array<int8_t, 256> BASE_CODE = []()
{
    array<int8_t, 256> t;
    t.fill(-1);
    t['A'] = t['a'] = 0;
    t['T'] = t['t'] = 1;
    t['G'] = t['g'] = 2;
    t['C'] = t['c'] = 3;
    return t;
}();

// Reads a FASTA or FASTQ file, plain or gzip-compressed (gzopen reads both). The format is
// detected from the first non-empty line: '>' = FASTA, '@' = FASTQ.
// * Every record is kept, in file order, so sequence i in the output is record i of the
//   file. Reads shorter than max_k are NOT removed (that used to shift all later
//   indices); they stay in the numbering but are not sketched, see sketching().
// * Lower case is converted to upper case and every character other than A, C, G, T
//   (N, IUPAC codes, ...) is deleted, the same as clean_seqs() in the Python code.
// * FASTQ: a record is  @header / sequence (one or more lines) / + line / quality. The quality
//   lines are skipped by length (they are read until as many quality characters as sequence
//   characters have been seen), because a quality line may itself start with '@' or '+'.
vector<string> read_fasta(const string &fasta_path, size_t max_k) {
    vector<string> seqs;
    gzFile fp = gzopen(fasta_path.c_str(), "rb");
    if (!fp) {
        cerr << "Error opening file: " << fasta_path << "\n";
        return seqs;
    }
    gzbuffer(fp, 1 << 20);

    bool in_record = false;
    // FASTQ state: 0 = expecting a header, 1 = reading sequence lines, 2 = skipping quality lines
    enum Format { UNKNOWN, FASTA, FASTQ } format = UNKNOWN;
    int fq_state = 0;
    size_t fq_seq_chars = 0, fq_qual_chars = 0; // raw characters before cleaning

    auto add_bases = [&](const string &l) {
        string &cur = seqs.back();
        for (char c : l) {
            int code = BASE_CODE[(unsigned char)c];
            if (code >= 0)
                cur += "ATGC"[code];
        }
    };
    auto handle_line = [&](string &l) {
        while (!l.empty() && (l.back() == '\n' || l.back() == '\r'))
            l.pop_back();
        if (format == FASTQ && fq_state == 2) { // quality line (may be empty only for an empty read)
            fq_qual_chars += l.size();
            if (fq_qual_chars >= fq_seq_chars)
                fq_state = 0;
            return;
        }
        if (l.empty())
            return;
        if (format == UNKNOWN && (l[0] == '>' || l[0] == '@'))
            format = (l[0] == '@') ? FASTQ : FASTA;
        if (format == FASTQ) {
            if (fq_state == 0) { // header line
                seqs.emplace_back();
                fq_seq_chars = fq_qual_chars = 0;
                fq_state = 1;
            } else if (l[0] == '+') { // separator line
                fq_state = (fq_seq_chars == 0) ? 0 : 2;
            } else { // sequence line
                fq_seq_chars += l.size();
                add_bases(l);
            }
            return;
        }
        if (l[0] == '>') {
            seqs.emplace_back();
            in_record = true;
            return;
        }
        if (!in_record) { // sequence without a header line: treat as one record
            seqs.emplace_back();
            in_record = true;
        }
        add_bases(l);
    };

    const int BUF = 1 << 16;
    vector<char> buf(BUF);
    string line;
    while (gzgets(fp, buf.data(), BUF)) {
        line.append(buf.data());
        if (line.back() == '\n') {
            handle_line(line);
            line.clear();
        }
    }
    if (!line.empty())
        handle_line(line); // last line without a trailing newline
    gzclose(fp);

    size_t n_short = 0;
    for (const auto &q : seqs)
        if (q.size() < max_k)
            ++n_short;
    if (n_short > 0)
        cerr << "Warning: " << n_short << " of " << seqs.size() << " sequences are shorter than max_k=" << max_k
             << " after removing non-ACGT characters; they keep their index but are not sketched\n";
    return seqs;
}

long long mask_seed = -1; // set with --seed; negative means "use random_device"
string mask_file_path;    // set with --mask_file

// Mask orders. Default (cyclic) mode: a mask entry m in 0..3 means rank(b) = (b - m) mod 4, so the preferred base is m and the
// order cycles A -> T -> G -> C (4 of the 24 possible orders). Permutation mode (a mask file with 4 digits per position, see
// load_masks): an entry is an index 0..23 into PERM_ORDER, the four bases from most to least preferred, so any order is allowed.
bool perm_mode = false;
int PERM_ORDER[24][4]; // PERM_ORDER[p][r] = base with rank r under permutation p
int PERM_RANK[24][4];  // PERM_RANK[p][b] = rank of base b under permutation p
void init_perm_tables()
{
    int a[4] = {0, 1, 2, 3};
    int p = 0;
    do
    {
        for (int r = 0; r < 4; ++r)
        {
            PERM_ORDER[p][r] = a[r];
            PERM_RANK[p][a[r]] = r;
        }
        ++p;
    } while (next_permutation(a, a + 4));
}
inline int preferred_base(int m) { return perm_mode ? PERM_ORDER[m][0] : m; }
inline int base_rank(int b, int m) { return perm_mode ? PERM_RANK[m][b] : (b - m + 4) % 4; }
// Base used to pad a substring that runs past the read end. Cyclic mode keeps the original value (m ^ 3, as in the Python
// code; not always the last-ranked base); permutation mode uses the last-ranked base.
inline int pad_base(int m) { return perm_mode ? PERM_ORDER[m][3] : (m ^ 3); }

vector<vector<int>> get_masks(int n_masks, int max_k)
{
    vector<vector<int>> masks(n_masks, vector<int>(max_k));
    mt19937 gen;
    if (mask_seed >= 0)
        gen.seed(static_cast<unsigned int>(mask_seed));
    else
    {
        random_device rd;
        gen.seed(rd());
    }
    uniform_int_distribution<> dist(0, 3);

    for (int i = 0; i < n_masks; ++i)
    {
        for (int j = 0; j < max_k; ++j)
        {
            masks[i][j] = dist(gen);
        }
    }
    return masks;
}

// Mask file formats (bases 0=A, 1=T, 2=G, 3=C, the same encoding as BASE_TO_INT and the Python code), one mask per line:
//   cyclic:      max_k characters, each 0-3 = the preferred base of that position (order cycles from it);
//   permutation: 4*max_k characters, 4 per position = the order of the four bases at that position, most preferred first
//                (e.g. "0123" = A,T,G,C). All lines of a file must use the same format.
bool load_masks(const string &path, int max_k, vector<vector<int>> &masks)
{
    ifstream in(path);
    if (!in)
        return false;
    masks.clear();
    string line;
    int file_mode = -1; // 0 cyclic, 1 permutation
    while (getline(in, line))
    {
        while (!line.empty() && (line.back() == '\r' || line.back() == ' '))
            line.pop_back();
        if (line.empty())
            continue;
        int mode = (int)line.size() == max_k ? 0 : ((int)line.size() == 4 * max_k ? 1 : -1);
        if (mode < 0)
        {
            cerr << "Error: mask file " << path << " has a line of length " << line.size()
                 << " but max_k is " << max_k << " (expected " << max_k << " or " << 4 * max_k << ")\n";
            exit(1);
        }
        if (file_mode >= 0 && mode != file_mode)
        {
            cerr << "Error: mask file " << path << " mixes the cyclic and permutation formats\n";
            exit(1);
        }
        file_mode = mode;
        for (char c : line)
            if (c < '0' || c > '3')
            {
                cerr << "Error: mask file " << path << " contains a character other than 0-3\n";
                exit(1);
            }
        vector<int> mask(max_k);
        for (int j = 0; j < max_k; ++j)
        {
            if (mode == 0)
            {
                mask[j] = line[j] - '0';
                continue;
            }
            int ord[4], seen = 0;
            for (int r = 0; r < 4; ++r)
            {
                ord[r] = line[4 * j + r] - '0';
                seen |= 1 << ord[r];
            }
            if (seen != 15)
            {
                cerr << "Error: mask file " << path << " has a position whose 4 digits are not an order of 0,1,2,3\n";
                exit(1);
            }
            int p = 0;
            while (!(PERM_ORDER[p][0] == ord[0] && PERM_ORDER[p][1] == ord[1] && PERM_ORDER[p][2] == ord[2] && PERM_ORDER[p][3] == ord[3]))
                ++p;
            mask[j] = p;
        }
        masks.push_back(mask);
    }
    if (file_mode == 1)
        perm_mode = true;
    return !masks.empty();
}

void save_masks(const string &path, const vector<vector<int>> &masks)
{
    ofstream out(path);
    for (const auto &mask : masks)
    {
        for (int x : mask)
        {
            if (perm_mode)
                for (int r = 0; r < 4; ++r)
                    out << PERM_ORDER[x][r];
            else
                out << x;
        }
        out << "\n";
    }
}
string reverse_complement(const string &seq)
{
    string rc;
    rc.reserve(seq.size());
    for (auto it = seq.rbegin(); it != seq.rend(); ++it)
    {
        switch (*it)
        {
        case 'A':
        case 'a':
            rc += 'T';
            break;
        case 'T':
        case 't':
            rc += 'A';
            break;
        case 'G':
        case 'g':
            rc += 'C';
            break;
        case 'C':
        case 'c':
            rc += 'G';
            break;
        default:
            rc += 'N'; // unknown
        }
    }
    return rc;
}
vector<int> to_int_seq(const string &seq)
{
    vector<int> int_seq(seq.size());
    for (size_t i = 0; i < seq.size(); ++i)
    {
        int code = BASE_CODE[(unsigned char)seq[i]];
        if (code < 0) // cannot happen: read_fasta keeps only A, C, G, T
        {
            cerr << "Internal error: unexpected character in sequence\n";
            abort();
        }
        int_seq[i] = code;
    }
    return int_seq;
}

pair<vector<int>, int> get_candidate_locs(const vector<int> &seq, const vector<int> &mask)
{
    int j = 0;
    vector<int> cur_idxs;
    for (int i = 0; i < (int)(seq.size()) - MIN_K; ++i)
        cur_idxs.push_back(i);
    // cout<<"curidxs ";
    // for(int i=0;i<cur_idxs.size();i++){
    //     cout<<cur_idxs[i]<<" ";
    // }
    // cout<<endl;
    // cout<<"seq size: " << seq.size() << endl;

    while (j < MAX_K)
    {
        vector<int> next_idxs;
        const int pref = preferred_base(mask[j]);
        for (int idx = 0; idx < cur_idxs.size(); ++idx)
        {
            if (cur_idxs[idx] < seq.size() && seq[cur_idxs[idx]] == pref)
                next_idxs.push_back(cur_idxs[idx]);
        }
        // cout << "nextids ";
        // for (int i = 0; i < next_idxs.size(); i++)
        // {
        //     cout << next_idxs[i] << " ";
        // }
        // cout << endl;

        if (next_idxs.empty())
        {
            vector<int> result;
            for (int idx : cur_idxs)
                result.push_back(idx - j);
            return {result, j};
        }
        else if (next_idxs.size() == 1)
        {
            return {{next_idxs[0] - j}, j + 1};
        }

        vector<int> new_cur_idxs;
        for (int loc : next_idxs)
        {
            if (loc + 1 < seq.size())
                new_cur_idxs.push_back(loc + 1);
        }

        cur_idxs = new_cur_idxs;
        ++j;
    }

    vector<int> result;
    for (int idx : cur_idxs)
        result.push_back(idx - MAX_K);
    return {result, MAX_K};
}

// ---- batch 32: faster first phase of the sketch (same algorithm, identical results) ------------------------------------
// get_candidate_locs above is kept unchanged as the reference. This version returns exactly the same candidate positions and the
// same n_matching (tests/test_sketch_impl.cpp compares them on random, repetitive and read-end-adversarial sequences), but:
//   - the sequence is a byte array (1 byte per base instead of 4);
//   - the list of all start positions is never built: the first filter scans the sequence directly;
//   - two buffers that live as long as the read are reused for every mask (the reference allocates about 13 vectors per call);
//   - the answer is written into w.res instead of a new vector.
struct CandWorkspace
{
    vector<int> A, B; // A = candidates (positions advanced by j), B = those that match the preferred base
    vector<int> res;  // result: start positions
};

int get_candidate_locs_fast(const uint8_t *seq, int size, const vector<int> &mask, CandWorkspace &w)
{
    if ((int)w.A.size() < size)
    {
        w.A.resize(size);
        w.B.resize(size);
    }
    int *A = w.A.data();
    int *B = w.B.data();
    vector<int> &res = w.res;
    const int lim = size - MIN_K; // the reference starts from every position i < size - MIN_K
    int nc = 0;                   // number of candidates in A (j > 0)
    for (int j = 0; j < MAX_K; ++j)
    {
        const int pref = preferred_base(mask[j]);
        int nn = 0;
        if (j == 0)
        {
            for (int i = 0; i < lim; ++i)
                if (seq[i] == pref)
                    B[nn++] = i;
        }
        else
        {
            for (int t = 0; t < nc; ++t)
            {
                const int c = A[t];
                if (c < size && seq[c] == pref)
                    B[nn++] = c;
            }
        }
        if (nn == 0)
        {
            res.clear();
            if (j == 0)
                for (int i = 0; i < lim; ++i)
                    res.push_back(i);
            else
                for (int t = 0; t < nc; ++t)
                    res.push_back(A[t] - j);
            return j;
        }
        if (nn == 1)
        {
            res.assign(1, B[0] - j);
            return j + 1;
        }
        nc = 0; // candidates for the next base: advance by one, drop those that would leave the read
        for (int t = 0; t < nn; ++t)
            if (B[t] + 1 < size)
                A[nc++] = B[t] + 1;
    }
    res.clear();
    for (int t = 0; t < nc; ++t)
        res.push_back(A[t] - MAX_K);
    return MAX_K;
}

int extend_candidates(const vector<int> &seq, const vector<int> &mask, vector<int> &candidate_locs, int n_matching)
{
    int j = n_matching;

    while (candidate_locs.size() > 1 && j < MAX_K)
    {
        int best = 4;
        vector<int> next_candidates;

        for (int loc : candidate_locs)
        {
            if (loc + j < seq.size())
            {
                int bm = base_rank(seq[loc + j], mask[j]);
                if (bm < best)
                {
                    best = bm;
                    next_candidates = {loc};
                }
                else if (bm == best)
                {
                    next_candidates.push_back(loc);
                }
            }
        }

        if (next_candidates.empty())
            break;
        candidate_locs = next_candidates;
        ++j;
    }

    return candidate_locs[0];
}

uint64_t hash_val(const vector<int> &seq, const vector<int> &mask, int lex_first_idx)
{
    uint64_t val = 0;
    for (int i = lex_first_idx; i < lex_first_idx + MAX_K && i < seq.size(); ++i)
    {
        val = val * 4 + (seq[i]);
    }

    int base_extend = max(0, MAX_K - (int)(seq.size() - lex_first_idx));
    if (base_extend > 0)
    {
        for (int i = (int)(mask.size()) - base_extend; i < (int)(mask.size()); ++i)
        {
            val = val * 4 + pad_base(mask[i]);
        }
    }

    return (val);
}

uint64_t lexicographic_first(const vector<int> &seq, const vector<int> &mask)
{
    // cout<<"reached inside lexicographic_first\n";
    auto [candidate_locs, n_matching] = get_candidate_locs(seq, mask);
    int lex_first_idx = extend_candidates(seq, mask, candidate_locs, n_matching);
    return hash_val(seq, mask, lex_first_idx);
}

uint64_t lexicographic_first_fast(const vector<int> &seq, const uint8_t *seq8, const vector<int> &mask, CandWorkspace &w)
{
    int n_matching = get_candidate_locs_fast(seq8, (int)seq.size(), mask, w);
    int lex_first_idx = extend_candidates(seq, mask, w.res, n_matching);
    return hash_val(seq, mask, lex_first_idx);
}

// ---- batch 38: two more implementations of the same sketch (same results as the reference; tests/test_sketch_impl.*) -------
//
// (a) Bitmap first phase. For each read, one bitmap per base (bit i set when base i is that base) is built once and shared by all
//     masks. The survivors after depth j are a bitmap over START positions: S_j = S_(j-1) AND (B[p_j] >> j). It returns exactly the
//     candidates (same order) and n_matching of get_candidate_locs, so extend_candidates and hash_val are reused unchanged.
//     Reference rules kept: starts i < size - MIN_K; a start whose substring has ended is dropped (its shifted bit is 0); if
//     nothing matches at depth j, the survivors that still have a base at depth j are returned; one match returns at once; after
//     MAX_K bases, only starts with i + MAX_K < size are returned (the reference drops a start when advancing past the read end).
struct BitReadIndex
{
    int size = 0, nw = 0;
    vector<uint64_t> B[4]; // B[b][w] bit t = (seq[64w + t] == b); one zero word of padding at the end
};

void build_bit_index(const uint8_t *seq, int size, BitReadIndex &R)
{
    R.size = size;
    R.nw = size / 64 + 2;
    for (int b = 0; b < 4; ++b)
        R.B[b].assign(R.nw, 0);
    for (int i = 0; i < size; ++i)
        R.B[seq[i]][i >> 6] |= 1ULL << (i & 63);
}

struct BitWorkspace
{
    vector<uint64_t> S, T;
    vector<int> res;
};

static inline uint64_t shifted_word(const vector<uint64_t> &B, int w, int j) // word w of (B >> j), 0 <= j < 64
{
    return j == 0 ? B[w] : ((B[w] >> j) | (B[w + 1] << (64 - j)));
}

static void bits_to_starts(const vector<uint64_t> &S, int lo, int hi, int below, vector<int> &out) // set bits < below, increasing
{
    out.clear();
    for (int w = lo; w <= hi; ++w)
    {
        uint64_t x = S[w];
        while (x)
        {
            int i = (w << 6) + __builtin_ctzll(x);
            if (i >= below)
                return;
            out.push_back(i);
            x &= x - 1;
        }
    }
}

int get_candidate_locs_bitmap(const BitReadIndex &R, const vector<int> &mask, BitWorkspace &w)
{
    const int size = R.size, nw = R.nw;
    const int lim = size - MIN_K;
    if ((int)w.S.size() < nw)
    {
        w.S.assign(nw, 0);
        w.T.assign(nw, 0);
    }
    if (lim <= 0) // no valid start: the reference returns an empty list with n_matching 0
    {
        w.res.clear();
        return 0;
    }
    // S = valid starts
    int lo = 0, hi = (lim - 1) >> 6;
    for (int x = lo; x <= hi; ++x)
        w.S[x] = ~0ULL;
    if (lim & 63)
        w.S[hi] = (1ULL << (lim & 63)) - 1;
    for (int j = 0; j < MAX_K; ++j)
    {
        const vector<uint64_t> &Bp = R.B[preferred_base(mask[j])];
        long long cnt = 0;
        int nlo = -1, nhi = -1;
        for (int x = lo; x <= hi; ++x)
        {
            uint64_t t = w.S[x] & shifted_word(Bp, x, j);
            w.T[x] = t;
            if (t)
            {
                cnt += __builtin_popcountll(t);
                if (nlo < 0)
                    nlo = x;
                nhi = x;
            }
        }
        if (cnt == 0)
        {
            bits_to_starts(w.S, lo, hi, size - j, w.res); // survivors that still have a base at depth j
            return j;
        }
        if (cnt == 1)
        {
            w.res.assign(1, (nlo << 6) + __builtin_ctzll(w.T[nlo]));
            return j + 1;
        }
        for (int x = nlo; x <= nhi; ++x)
            w.S[x] = w.T[x];
        lo = nlo;
        hi = nhi;
    }
    bits_to_starts(w.S, lo, hi, size - MAX_K, w.res);
    return MAX_K;
}

uint64_t lexicographic_first_bitmap(const vector<int> &seq, const BitReadIndex &R, const vector<int> &mask, BitWorkspace &w)
{
    int n_matching = get_candidate_locs_bitmap(R, mask, w);
    int lex_first_idx = extend_candidates(seq, mask, w.res, n_matching);
    return hash_val(seq, mask, lex_first_idx);
}

// (b) Suffix-array descent. For each read, the valid starts i < size - MIN_K are sorted once by their first MAX_K bases (2 bits per
//     base, left-aligned 64-bit key; shorter substrings at the read end are zero-filled and placed before equal keys by length).
//     For any prefix, the starts that share it form one contiguous range, whatever order is later used to choose among them. Per
//     mask, a greedy walk takes at each depth j the existing next base with the best rank under mask[j]; a substring that ends at
//     depth j (at most one per read) sits first in its range and is skipped while another start continues, as the reference drops
//     ended candidates. The walk stops when one start is left or after MAX_K bases (then all starts left share the same MAX_K
//     bases). The sketch is hash_val of the chosen start, so padding is applied exactly as in the reference.
//     Assumes MAX_K <= 32 (one 64-bit key per start), as the rest of this program does.
struct SAReadIndex
{
    int n = 0;
    vector<uint64_t> key; // sorted keys
    vector<int> start;    // start positions, in key order
    vector<uint8_t> len;  // min(MAX_K, size - start)
};

void build_sa_index(const uint8_t *seq, int size, SAReadIndex &R)
{
    const int lim = size - MIN_K;
    R.n = max(0, lim);
    vector<pair<uint64_t, uint32_t>> v(R.n); // (key, (len << 24) | start) -- start < 2^24 assumed for reads
    // rolling key from the right: key_i = (c_i << 62) | (key_(i+1) >> 2), truncated to MAX_K bases
    const uint64_t keep = MAX_K >= 32 ? ~0ULL : ~((1ULL << (64 - 2 * MAX_K)) - 1);
    uint64_t k = 0;
    for (int i = size - 1; i >= 0; --i)
    {
        k = ((uint64_t)seq[i] << 62) | (k >> 2);
        k &= keep;
        if (i < lim)
        {
            int l = min(MAX_K, size - i);
            v[i] = {k, ((uint32_t)l << 24) | (uint32_t)i};
        }
    }
    sort(v.begin(), v.end()); // by key, then by length (shorter first), then by start
    R.key.resize(R.n);
    R.start.resize(R.n);
    R.len.resize(R.n);
    for (int t = 0; t < R.n; ++t)
    {
        R.key[t] = v[t].first;
        R.len[t] = (uint8_t)(v[t].second >> 24);
        R.start[t] = (int)(v[t].second & 0xFFFFFF);
    }
}

static inline int code_at(uint64_t key, int j) { return (int)((key >> (62 - 2 * j)) & 3); }

int sa_descend(const SAReadIndex &R, const vector<int> &mask) // returns the chosen start (smallest start among ties)
{
    int lo = 0, hi = R.n; // [lo, hi)
    for (int j = 0; j < MAX_K && hi - lo > 1; ++j)
    {
        if (R.len[lo] == j) // the one start whose substring ended at this depth: worse than any base, skip it
            ++lo;
        // boundaries of the four next-base ranges in [lo, hi); codes are non-decreasing in this range
        int bnd[5];
        bnd[0] = lo;
        bnd[4] = hi;
        if (hi - lo <= 16)
        {
            int t = lo;
            for (int c = 0; c < 4; ++c)
            {
                while (t < hi && code_at(R.key[t], j) == c)
                    ++t;
                bnd[c + 1] = t;
            }
        }
        else
        {
            for (int c = 1; c < 4; ++c)
            {
                int a = bnd[c - 1], b = hi;
                while (a < b) // first index with code >= c
                {
                    int m = (a + b) >> 1;
                    if (code_at(R.key[m], j) < c)
                        a = m + 1;
                    else
                        b = m;
                }
                bnd[c] = a;
            }
        }
        int best = 4, bc = -1;
        for (int c = 0; c < 4; ++c)
            if (bnd[c + 1] > bnd[c])
            {
                int r = base_rank(c, mask[j]);
                if (r < best)
                {
                    best = r;
                    bc = c;
                }
            }
        lo = bnd[bc];
        hi = bnd[bc + 1];
    }
    // Ties left after MAX_K bases are identical over MAX_K bases, and every one of them has len == MAX_K: an entry of length
    // j < MAX_K is skipped at depth j while two or more entries are left (above), and the walk stops once one is left. Equal
    // keys with equal lengths are sorted by start (sort key (len << 24) | start), so start[lo] is the smallest start, which is
    // the one the reference returns. (batch 39: replaces a scan of [lo, hi) that cost O(n) on a homopolymer.)
    return R.start[lo];
}

uint64_t lexicographic_first_sa(const vector<int> &seq, const SAReadIndex &R, const vector<int> &mask)
{
    return hash_val(seq, mask, sa_descend(R, mask));
}

string convert_hash_to_string(uint64_t hash, vector<int> mask)
{
    string result;
    int i = mask.size() - 1;
    while (hash > 0)
    {
        int digit = hash % 4;
        if (digit == 0)
            result += mask[i];
        else
            result += '_';

        hash /= 4;
        i--;
    }
    reverse(result.begin(), result.end());
    return result;
}

uint64_t naivelexicfirst(const vector<int> &seq, const vector<int> &mask)
{
    uint64_t min_hash = UINT64_MAX;
    uint64_t rolling_hash = 0;
    uint64_t hash = 0;
    uint64_t finans = 0;

    int l = mask.size();
    string minstring;
    // cout << "l: " << l << endl;
    string s = "";
    for (int i = 0; i < l; i++)
    {
        rolling_hash = rolling_hash * 4 + (mask[i] ^ seq[i]);
        hash = hash * 4 + seq[i];
        if (seq[i] == 0)
            s += 'A';
        else if (seq[i] == 1)
            s += 'T';
        else if (seq[i] == 2)
            s += 'G';
        else if (seq[i] == 3)
            s += 'C';
    }

    // cout << "rolling_hash: " << rolling_hash << " " << convert_hash_to_string(rolling_hash, mask) << endl;
    min_hash = min(min_hash, rolling_hash);

    for (int i = 1; i <= seq.size() - l; i++)
    {
        rolling_hash = 0;
        hash = 0;
        // cout<< "len of s " << s.length() << endl;
        s = "";
        for (int j = 0; j < l; j++)
        {
            rolling_hash = rolling_hash * 4 + (mask[j] ^ seq[i + j]);
            hash = hash * 4 + seq[i + j];
            if (seq[i + j] == 0)
                s += 'A';
            else if (seq[i + j] == 1)
                s += 'T';
            else if (seq[j + i] == 2)
                s += 'G';
            else if (seq[i + j] == 3)
                s += 'C';
        }
        if (rolling_hash < min_hash)
        {
            min_hash = rolling_hash;
            minstring = s;
            finans = hash;

            // cout << "rolling_hash: " << rolling_hash << " " << convert_hash_to_string(rolling_hash, mask) << endl;
        }
    }
    // cout << "minstring: " << minstring << endl;
    return finans;
}
/*
int main()

{
    string dna_sequence = "ACGTACGTGCTACATAGCTAGTCAG"; // Example sequence
    vector<int> int_seq = to_int_seq(dna_sequence);

    // Generate one random mask
    vector<vector<int>> masks = get_masks(1, 6);
    vector<int> mask = masks[0];

    for (int i = 0; i < mask.size(); ++i)
    {
        cout << mask[i] << " ";
    }
    cout << endl;
    for (int i = 0; i < mask.size(); i++)
    {

        if (mask[i] == 0)
            cout << 'A';
        else if (mask[i] == 1)
            cout << 'T';
        else if (mask[i] == 2)
            cout << 'G';
        else if (mask[i] == 3)
            cout << 'C';
    }
    cout << endl;
    // Compute lexicographic hash for original sequence
    int hash_original = lexicographic_first(int_seq, mask);

    int hash_naive = naivelexicfirst(int_seq, mask);

    // Compute for reverse complement
    string rc_sequence = reverse_complement(dna_sequence);
    vector<int> int_rc_seq = to_int_seq(rc_sequence);
    // int hash_rc = lexicographic_first(int_rc_seq, mask);

    cout << "Original sequence: " << dna_sequence << endl;
    cout << "Reverse complement: " << rc_sequence << endl;
    cout << "Hash (original): " << hash_original << endl;
    cout << "Hash (naive): " << hash_naive << endl;
    cout << "Hash (naive): " << convert_hash_to_string(hash_naive, mask) << endl;

    // cout << "Hash (rev comp): " << hash_rc << endl;
    // cout << "Min Hash (canonical): " << min(hash_original, hash_rc) << endl;

    return 0;
}*/

pair<vector<uint64_t>, vector<uint64_t>> get_seq_sketch(const string &seq,const vector<vector<int>> &masks)
{
    auto seq_int = to_int_seq(seq);
    vector<uint64_t> sketch, sketch_rc;

    // cout<<"reached inside get_seq_sketch\n";

    if (SKETCH_IMPL == 2 || SKETCH_IMPL == 3)
    {
        BitReadIndex bi;
        BitWorkspace bw;
        SAReadIndex si;
        auto one_strand = [&](const vector<int> &si_seq, vector<uint64_t> &out)
        {
            vector<uint8_t> s8(si_seq.begin(), si_seq.end());
            if (SKETCH_IMPL == 2)
            {
                build_bit_index(s8.data(), (int)s8.size(), bi);
                for (const auto &mask : masks)
                    out.push_back(lexicographic_first_bitmap(si_seq, bi, mask, bw));
            }
            else
            {
                build_sa_index(s8.data(), (int)s8.size(), si);
                for (const auto &mask : masks)
                    out.push_back(lexicographic_first_sa(si_seq, si, mask));
            }
        };
        one_strand(seq_int, sketch);
        if (RC)
            one_strand(to_int_seq(reverse_complement(seq)), sketch_rc);
        return {sketch, sketch_rc};
    }
    if (SKETCH_IMPL == 1)
    {
        CandWorkspace w;
        vector<uint8_t> seq8(seq_int.begin(), seq_int.end());
        for (const auto &mask : masks)
            sketch.push_back(lexicographic_first_fast(seq_int, seq8.data(), mask, w));
        if (RC)
        {
            auto seq_int_rc = to_int_seq(reverse_complement(seq));
            vector<uint8_t> seq8_rc(seq_int_rc.begin(), seq_int_rc.end());
            for (const auto &mask : masks)
                sketch_rc.push_back(lexicographic_first_fast(seq_int_rc, seq8_rc.data(), mask, w));
        }
        return {sketch, sketch_rc};
    }
    for (const auto &mask : masks)
    {
        sketch.push_back(lexicographic_first(seq_int, mask)); // Assuming one hash value per mask
    }
    if (RC)
    {
        auto rc_seq = reverse_complement(seq);
        auto seq_int_rc = to_int_seq(rc_seq);
        for (const auto &mask : masks)
        {
            sketch_rc.push_back(lexicographic_first(seq_int_rc, mask));
        }
    }
    return {sketch, sketch_rc};
}

pair<vector<vector<uint64_t>>, int> sketching(const vector<string> &seqs,const vector<vector<int>> &masks,
          int n_threads, bool rc, int max_k, int min_k)
{

    // shared_masks = masks;
    RC = rc;

    vector<vector<uint64_t>> sketches(seqs.size());
    vector<vector<uint64_t>> sketches_rc;

    int n_seq = seqs.size();
    cout << "sketching " << n_seq << " sequences\n";
    sketches.resize(n_seq);
    if (rc)
        sketches_rc.resize(n_seq);

    // write seq number to file

    // ofstream seq_num_file("seq_num.txt");
    // if (!seq_num_file.is_open())
    // {
    //     cerr << "Error opening file for writing sequence numbers." << endl;
    //     return {};
    // }

#pragma omp parallel for num_threads(n_threads) schedule(static)
    for (int i = 0; i < n_seq; ++i)
    {
        // cout<<"sketching sequence "<<i<<endl;
        // seq_num_file << i << endl;
        if (seqs[i].size() < max_k)
        {
            // cout<<"sketching sequence "<<i<<" with size less than max_k "<<max_k<<endl;
            continue;
        }
        auto [sketch, sketch_rc] = get_seq_sketch(seqs[i], masks);
        sketches[i] = sketch;
        if (rc)
            sketches_rc[i] = sketch_rc;
    }

    if (rc)
    {
        // Concatenate original and RC sketches
        sketches.insert(sketches.end(), sketches_rc.begin(), sketches_rc.end());
    }

    int cnt = 0;
    for (int i = 0; i < sketches.size(); i++)
    {
        if (sketches[i].size() == 0)
        {
            cnt++;
        }
    }
    cout << "sketches with 0 size: " << cnt << endl;

    return {sketches, n_seq};
}

/*
int main() {
    int n_cpu = 4;
    bool rc = false;
    int max_k = 5, min_k = 3;

    // Dummy sequences (name, sequence)
    vector<pair<string, string>> seqs = {
        {"read1", "ACGTACGT"},
        {"read2", "TGCATGCA"},
        {"read3", "GGCCATTA"}
    };

    // Dummy masks (like hash functions)
    vector<string> seqs_str;
    for (const auto& seq : seqs) {
        seqs_str.push_back(seq.second);
    }

    vector<vector<int>> masks = get_masks(10, max_k);
    for(auto mask : masks){
        for(auto x : mask)
        {
            if(x==0)
                cout<<'A';
            else if(x==1)
                cout<<'T';
            else if(x==2)
                cout<<'G';
            else if(x==3)
                cout<<'C';
        }
        cout<<endl;
    }


    auto [sketches, n_seq] = sketching(seqs_str, masks, n_cpu, rc, max_k, min_k);

    // Output
    cout << "Total sequences: " << n_seq << "\n";
    for (int i = 0; i < sketches.size(); ++i) {
        cout << "Sketch " << i + 1 << ": ";
        for (auto x : sketches[i]) cout << x << " ";
        cout << "\n";
    }

    return 0;
}


*/

// using vector<vector<uint64_t>> = vector<vector<uint64_t>>;
// using MatchSets = map<int, vector<vector<int>>>; // match length -> list of groups
// using vector<map<int, vector<vector<int>>>> = vector<map<int, vector<vector<int>>>>;
// using pair<int, pair<int, char>> = pair<int, pair<int, char>>; // (_i1, (_i2, strand))

// Forward declarations
vector<map<int, vector<vector<int>>>> prefix_tree_multiproc(const vector<vector<uint64_t>> &sketches, int n_hash, int max_k, int min_k, int n_cpu);
map<int, vector<vector<int>>> get_matching_sets(const vector<vector<uint64_t>> &sketches, int sketch_idx, int max_k, int min_k);
map<pair<int, pair<int, char>>, int> bottom_up_pair_aggregation(
    const vector<map<int, vector<vector<int>>>> &all_matching_sets,
    int n_seq,
    int n_pairs,
    int max_k,
    int min_k);

// Main pairwise comparison function
map<pair<int, pair<int, char>>, int> pairwise_comparison(
    const vector<vector<uint64_t>> &sketches,
    int n_seq,
    int n_hash,
    int n_cpu,
    float alpha,
    int max_k,
    int min_k)
{
    int n_pairs = (alpha > 0) ? static_cast<int>(n_seq * alpha) : INT_MAX;
    cout<<"n_seq: " << n_seq<<"alpha "<<alpha << endl;
    cout<<"n_pairs: " << n_pairs << endl;
    vector<map<int, vector<vector<int>>>> all_matching_sets = prefix_tree_multiproc(sketches, n_hash, max_k, min_k, n_cpu);
    return bottom_up_pair_aggregation(all_matching_sets, n_seq, n_pairs, max_k, min_k);
}

vector<map<int, vector<vector<int>>>> prefix_tree_multiproc(const vector<vector<uint64_t>> &sketches, int n_hash, int max_k, int min_k, int n_cpu)
{
    vector<map<int, vector<vector<int>>>> all_sets(n_hash); 
    vector<thread> threads;

    
    int current_idx = 0;
    mutex idx_mutex;

    auto worker = [&]()
    {
        while (true)
        {
            int i;
            {
                lock_guard<mutex> lock(idx_mutex);
                if (current_idx >= n_hash)
                    break;
                i = current_idx++;
            }
            all_sets[i] = get_matching_sets(sketches, i, max_k, min_k);
        }
    };

    for (int t = 0; t < n_cpu; ++t)
    {
        threads.emplace_back(worker);
    }

    for (auto &t : threads)
    {
        t.join();
    }

    return all_sets;
}


map<int, vector<vector<int>>> get_matching_sets(const vector<vector<uint64_t>> &sketches, int sketch_idx, int max_k, int min_k)
{
    int n = sketches.size();
    vector<vector<int>> subtrees = {vector<int>(n)};
    iota(subtrees[0].begin(), subtrees[0].end(), 0); 

    map<int, vector<vector<int>>> matching_sets;

    for (int k = 0; k < max_k; ++k)
    {
        vector<vector<int>> next_subtrees;

        for (const auto &seq_idxs : subtrees)
        {
            vector<int> partitions[4]; // DNA bases: 0, 1, 2, 3
            for (int idx : seq_idxs)
            {
                if (sketches[idx].size() <= sketch_idx)
                    continue; // Skip if no sketch
                uint64_t val = sketches[idx][sketch_idx];
                int ch = (val >> (2 * (max_k - k - 1))) & 3;
                partitions[ch].push_back(idx);
            }
            for (int i = 0; i < 4; ++i)
            {
                if (partitions[i].size() > 1)
                {
                    next_subtrees.push_back(partitions[i]);
                }
            }
        }

        if (next_subtrees.empty())
            break;
        subtrees = next_subtrees;

        if (k + 1 >= min_k)
        {
            matching_sets[k + 1] = subtrees;
        }
    }

    return matching_sets;
}

// Aggregate all pairwise max-match-lengths with strand awareness
map<pair<int, pair<int, char>>, int> bottom_up_pair_aggregation(
    const vector<map<int, vector<vector<int>>>> &all_matching_sets,
    int n_seq,
    int n_pairs,
    int max_k,
    int min_k)
{

    map<pair<int, pair<int, char>>, int> pair_match_lens;

    for (int k = max_k; k >= min_k; --k)
    {
        for (const auto &matching_sets : all_matching_sets)
        {
            auto it = matching_sets.find(k);
            if (it == matching_sets.end())
                continue;

            for (const auto &group : it->second)
            {
                for (int i1 : group)
                {
                    for (int i2 : group)
                    {
                        int _i1 = i1 % n_seq;
                        int _i2 = i2 % n_seq;
                        if (_i2 > _i1)
                        {
                            char strand = '+';
                            // cout<<"i1: " << i1 << " i2: " << i2 << endl;
                            // cout<<"n_seq: " << n_seq << endl;
                            if((i1>=n_seq && i2<n_seq) || (i1<n_seq && i2>=n_seq))
                            {
                                strand = '-';

                            }
                            pair<int, pair<int, char>> key = {_i1, {_i2, strand}};
                            if (pair_match_lens.find(key) == pair_match_lens.end())
                            {
                                pair_match_lens[key] = k;
                                if (pair_match_lens.size() == static_cast<size_t>(n_pairs))
                                {
                                    return pair_match_lens;
                                }
                            }
                        }
                    }
                }
            }
        }
    }

    return pair_match_lens;
}

int main(int argc, char *argv[])
{
    init_perm_tables();
    string out_dir;
    string fasta_path;
    string method = "lexichash";
    float alpha = 0.1;
    // Simple manual parsing
    for (int i = 1; i < argc; ++i)
    {
        string arg = argv[i];
        if (arg == "--out" && i + 1 < argc)
        {
            out_dir = argv[++i];
        }
        else if (arg == "--fasta" && i + 1 < argc)
        {
            fasta_path = argv[++i];
        }
        else if (arg == "--method" && i + 1 < argc)
        {
            method = argv[++i];
        }
        // Add more args as needed
        else if (arg == "--n_cpu" && i + 1 < argc)
        {
            n_cpu = stoi(argv[++i]);
        }
        else if (arg == "--min_k" && i + 1 < argc)
        {
            min_k = stoi(argv[++i]);
        }
        else if (arg == "--max_k" && i + 1 < argc)
        {
            max_k = stoi(argv[++i]);
        }
        else if (arg == "--n_hash" && i + 1 < argc)
        {
            n_hash = stoi(argv[++i]);
        }
        else if (arg =="--alpha" && i + 1 < argc)
        {
            alpha = stof(argv[++i]);
        }
        else if (arg == "--seed" && i + 1 < argc)
        {
            mask_seed = stoll(argv[++i]);
        }
        else if (arg == "--mask_file" && i + 1 < argc)
        {
            mask_file_path = argv[++i];
        }
        else if (arg == "--no_rc")
        {
            RC = false;
        }
        else if (arg == "--sketch_impl" && i + 1 < argc)
        {
            string v = argv[++i];
            if (v == "ref")
                SKETCH_IMPL = 0;
            else if (v == "fast")
                SKETCH_IMPL = 1;
            else if (v == "bitmap")
                SKETCH_IMPL = 2;
            else if (v == "sa")
                SKETCH_IMPL = 3;
            else
            {
                cerr << "Error: --sketch_impl must be ref, fast, bitmap or sa\n";
                return 1;
            }
        }
        
        
        else if (arg == "--help")
        {
            cout << "Usage: " << argv[0] << " --out <dir> --fasta <file> [--method <lexichash|minhash>]\n";
            return 0;
        }
        // Add more args as needed
    }

    // Check required
    if (out_dir.empty() || fasta_path.empty())
    {
        cerr << "Usage: " << argv[0] << " --out <dir> --fasta <file> [--method <lexichash|minhash>]\n";
        return 1;
    }

    // Validation
    if (max_k < 1 || max_k > 32)
    {
        cerr << "Error: max_k must be between 1 and 32 (k-mers are packed into 64 bits)\n";
        return 1;
    }
    if (min_k < 1 || min_k > max_k)
    {
        cerr << "Error: min_k must be between 1 and max_k\n";
        return 1;
    }
    // The sketching code reads the upper-case globals; keep them in sync with the flags.
    MIN_K = min_k;
    MAX_K = max_k;
    if (method != "lexichash" && method != "minhash")
    {
        cerr << "Error: method must be 'lexichash' or 'minhash'\n";
        return 1;
    }

    // Output to confirm
    cout << "out_dir = " << out_dir << "\n";
    cout << "fasta_path = " << fasta_path << "\n";
    cout << "method = " << method << "\n";
    cout << "n_cpu = " << n_cpu << "\n";
    cout << "min_k = " << min_k << "\n";
    cout << "max_k = " << max_k << "\n";
    cout << "n_hash = " << n_hash << "\n";
    cout << "RC = " << (RC ? "true" : "false") << "\n";
    cout << "sketch_impl = " << (SKETCH_IMPL == 1 ? "fast" : "ref") << "\n";
    cout<< "alpha = " << alpha << "\n";
    // Start timing

    auto start_program = chrono::high_resolution_clock::now();

    // Read FASTA file
    vector<string> seqs;
    
    seqs= read_fasta(fasta_path, max_k);

    cout << "Read " << seqs.size() << " sequences from " << fasta_path << "\n";
    // Generate masks

    cout << "Generating masks...\n\n\n";
    auto start = chrono::high_resolution_clock::now();
    
    vector<vector<int>> masks;
    if (!mask_file_path.empty() && load_masks(mask_file_path, max_k, masks))
    {
        n_hash = (int)masks.size();
        cout << "Loaded " << n_hash << " masks from " << mask_file_path << "\n";
    }
    else
    {
        masks = get_masks(n_hash, max_k);
        if (!mask_file_path.empty())
        {
            save_masks(mask_file_path, masks);
            cout << "Saved " << masks.size() << " masks to " << mask_file_path << "\n";
        }
    }
    shared_masks = masks;

    // vector<vector<int>> masks;

    // //read masks from file masks.txt space separated and each mask on newline
    // ifstream mask_file("masks.txt");
    // if (!mask_file.is_open())
    // {
    //     cerr << "Error: Could not open masks file masks.txt\n";
    //     return 1;
    // }
    // string line;
    // while (getline(mask_file, line))
    // {
    //     vector<int> mask;
    //     istringstream iss(line);
    //     int val;
    //     while (iss >> val)
    //     {
    //         mask.push_back(val);
    //     }
    //     masks.push_back(mask);
    // }
    // mask_file.close();
    cout << "masks size: " << masks.size() << endl;

    //print masks to a file
    // ofstream mask_file(out_dir + "/masks.txt");
    // if (!mask_file.is_open())
    // {
    //     cerr << "Error: Could not open output file " << out_dir + "/masks.txt" << "\n";
    //     return 1;
    // }
    // for (const auto &mask : masks)
    // {
    //     for (int i = 0; i < mask.size(); i++)
    //     {
    //         if (mask[i] == 0)
    //             mask_file << 'A';
    //         else if (mask[i] == 1)
    //             mask_file << 'T';
    //         else if (mask[i] == 2)
    //             mask_file << 'G';
    //         else if (mask[i] == 3)
    //             mask_file << 'C';
    //     }
    //     mask_file << endl;
    // }


    cout << "Generated " << masks.size() << " masks\n";
    
    auto [sketches, n_seq] = sketching(seqs, masks, n_cpu, RC, max_k, min_k);


    //save sketches to file
    ofstream sketch_file(out_dir + "/sketches.txt");
    if (!sketch_file.is_open())
    {
        cerr << "Error: Could not open output file " << out_dir + "/sketches.txt" << "\n";
        return 1;
    }
    for (int i = 0; i < sketches.size(); i++)
    {
        sketch_file << "Sketch " << i + 1 << ": ";
        for (auto x : sketches[i])
        {
            sketch_file << x << " ";
        }
        sketch_file << "\n";
    }

    cout << "# sequences: " << n_seq << endl;

    //    utils.print_clocktime(start, perf_counter(), 'sketching')
    cout << "Sketching took: " << chrono::duration_cast<chrono::milliseconds>(chrono::high_resolution_clock::now() - start).count() << " ms\n";

    cout << "Pairwise comparison...\n\n\n";
    // Pairwise comparison
    auto start_pairwise = chrono::high_resolution_clock::now();

    auto pairwise_results = pairwise_comparison(sketches, n_seq, n_hash, n_cpu, alpha, max_k, min_k);
    cout << "Pairwise comparison took: " << chrono::duration_cast<chrono::milliseconds>(chrono::high_resolution_clock::now() - start_pairwise).count() << " ms\n";

    // Output results
    ofstream out_file(out_dir + "/pairwise_results.txt");
    if (!out_file.is_open())
    {
        cerr << "Error: Could not open output file " << out_dir + "/pairwise_results.txt" << "\n";
        return 1;
    }
    for (const auto &pair : pairwise_results)
    {
        out_file << pair.first.first+1 << "\t" << pair.first.second.first +1 << "\t" << pair.second << "\t" << pair.first.second.second<< "\n";
    }
    out_file.close();

    cout << "Pairwise results written to " << out_dir + "/pairwise_results.txt" << "\n";
    // End timing
    auto end_program = chrono::high_resolution_clock::now();

    cout << "Total program took: " << chrono::duration_cast<chrono::milliseconds>(end_program - start_program).count() << " ms\n";
}