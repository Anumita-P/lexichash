// Reconstruct the position each sketch value was taken from, using the reference selection code unchanged.
//
// The sketch output (sketches.txt) holds values only. This program includes mycode/lexic_hash.cpp of branch
// sketch-speed as is (its main renamed) and, for every row (read, then reverse complements) and mask, runs
// get_candidate_locs_fast + extend_candidates (the batch-32 first phase, tested identical to get_candidate_locs) and
// hash_val. It writes:
//   pos.bin   int32  [rows x masks]  start of the selected suffix in that row's own string (rc rows: in the rc string)
//   ntie.bin  int32  [rows x masks]  candidates left when extend_candidates stopped (> 1: equal suffixes, first kept)
//   val.bin   uint64 [rows x masks]  the value recomputed from that position, to compare with sketches.txt
//   len.bin   int32  [reads]         read length after read_fasta's cleaning (added 15 Dec 2026)
// With --check_ref N it also runs the reference get_candidate_locs on the first N reads and counts disagreements.
//
//   g++ -O3 -march=native -fopenmp -std=c++17 -o sketch_positions sketch_positions.cpp -I <sketch-speed>/mycode
//   sketch_positions <fasta> <mask_file> <rc 0|1> <out_dir> [--check_ref N]
#define main lexichash_main
#include "lexic_hash.cpp"
#undef main

#include <fstream>
#include <cstdio>

int main(int argc, char **argv)
{
    if (argc < 5)
    {
        fprintf(stderr, "usage: %s fasta mask_file rc out_dir [--check_ref N]\n", argv[0]);
        return 1;
    }
    string fasta = argv[1], mfile = argv[2], out = argv[4];
    bool rc = atoi(argv[3]) != 0;
    int check_ref = 0;
    if (argc >= 7 && string(argv[5]) == "--check_ref")
        check_ref = atoi(argv[6]);
    init_perm_tables();
    MIN_K = 14;
    MAX_K = 32;
    vector<vector<int>> masks;
    if (!load_masks(mfile, MAX_K, masks))
    {
        fprintf(stderr, "cannot load masks\n");
        return 1;
    }
    vector<string> seqs = read_fasta(fasta, MAX_K);
    int n = seqs.size(), m = masks.size(), rows = rc ? 2 * n : n;
    vector<int32_t> pos((size_t)rows * m, -1), ntie((size_t)rows * m, 0);
    vector<uint64_t> val((size_t)rows * m, 0);
    long long ref_bad = 0, ref_checked = 0;
#pragma omp parallel for schedule(dynamic, 4) reduction(+ : ref_bad, ref_checked)
    for (int r = 0; r < rows; ++r)
    {
        const string &s0 = seqs[r % n];
        if ((int)s0.size() < MAX_K)
            continue;
        string s = r < n ? s0 : reverse_complement(s0);
        vector<int> si = to_int_seq(s);
        vector<uint8_t> s8(si.begin(), si.end());
        CandWorkspace w;
        for (int k = 0; k < m; ++k)
        {
            int nm = get_candidate_locs_fast(s8.data(), (int)si.size(), masks[k], w);
            vector<int> cand = w.res;
            if (check_ref && (r % n) < check_ref)
            {
                auto [rc_locs, rn] = get_candidate_locs(si, masks[k]);
                vector<int> c2 = rc_locs;
                int i1 = extend_candidates(si, masks[k], c2, rn);
                vector<int> c1 = cand;
                int i0 = extend_candidates(si, masks[k], c1, nm);
                ref_checked++;
                if (i1 != i0 || rn != nm)
                    ref_bad++;
            }
            int idx = extend_candidates(si, masks[k], cand, nm);
            size_t o = (size_t)r * m + k;
            pos[o] = idx;
            ntie[o] = (int)cand.size();
            val[o] = hash_val(si, masks[k], idx);
        }
    }
    auto dump = [&](const string &f, const void *p, size_t bytes)
    {
        ofstream o(out + "/" + f, ios::binary);
        o.write((const char *)p, bytes);
    };
    dump("pos.bin", pos.data(), pos.size() * 4);
    dump("ntie.bin", ntie.data(), ntie.size() * 4);
    dump("val.bin", val.data(), val.size() * 8);
    vector<int32_t> lens(n);
    for (int i = 0; i < n; ++i)
        lens[i] = (int32_t)seqs[i].size();
    dump("len.bin", lens.data(), lens.size() * 4);
    printf("rows %d masks %d reads %d\n", rows, m, n);
    if (check_ref)
        printf("reference first phase checked on %lld (row, mask) cells: %lld disagreements\n", ref_checked, ref_bad);
    return 0;
}
