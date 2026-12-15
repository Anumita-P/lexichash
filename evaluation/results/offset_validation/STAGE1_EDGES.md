# Stage 1: per-edge location truth (16 Dec 2026)

Plan: `evaluation/PLAN_edge_truth_and_retrieval.md` (approved with Amendments A1–A4; A0 pending, which affects Stage 2 only).
Code: `evaluation/offset_validation/stage1_edges.py`. Gap 500 bp. Values are medians (range) over data sets of each set's mean
over seeds, unless stated. Per-run tables: `stage1_edges_{nctc,sim,ecoli,malaria}.csv`.

**Checks.** Every run reproduces the committed triangle counts and parity shares (D1). Every run with a committed reference
table also reproduces its D2 and D3 values exactly: NCTC 114, simulations 114 and malaria 3 runs. *E. coli* now uses the new
CIGAR placements (Amendment A1), so its paths are new and have no committed values to match.

***E. coli* mapping (A1).** MG1655 (GCF_000005845.2, md5 checked) is the reference the provided truth was built on. All six
sets pass the gate: 100% of reads have a primary alignment over ≥ 50% of the read, with median identity 0.9995 (HiFi) and
0.876–0.878 (Nanopore). Every uniquely placed read agrees with the provided truth interval within 100 bp.
`ecoli_mapping_gate.csv`.

## Edge categories (single-cluster pool edges)

| Cohort | At the right location | Wrong location, reads overlap | Reads do not overlap | Unknown |
|---|---|---|---|---|
| NCTC (38) | 87% (44–96%) | 0.02% (0–0.12%) | 8.7% (3.8–45%) | 2.8% (0.03–19%) |
| Error-free simulations (38) | 71% (31–95%) | 0% (0–0.18%) | 29% (5–69%) | 0% |
| *E. coli* (6) | 97% (84–99%) | 0% (0–0.01%) | 2.7% (0.6–6.4%) | 0.6% (0–9%) |
| *P. falciparum* (3 seeds) | 33% | 0.06% | 35% | 32% |

- **Edges at a wrong location between reads that do overlap are rare** everywhere: at most 0.18% of edges. The common error is
  an edge between reads that **do not overlap**. Such an edge is a false pair, which is exactly what Stage 2 measures.
- **"Unknown" splits two ways** (`stage1_unknown_split.csv`):
  - a read is not uniquely placed: NCTC 2.5% (max 18%), *P. falciparum* 26%;
  - a matched base lies outside a read's aligned part: NCTC 0.2% (max 2%), *P. falciparum* 8%.
- **The D3 audit's malaria strand errors are explained.** Every malaria path that the audit flagged with a strand error, despite
  overlapping reads (974–1,177 per seed), contains an edge of the second kind, or in seed 1 also one of the 14 wrong-location
  edges. None consists of edges at the right location only. Such reads may carry sequence that does not align where the rest of
  the read does; that is a hypothesis, not tested here.
- **The 61 error-free parity triangles** (`stage1_sim_parity_triangles.csv`): each has exactly one wrong-location edge and two
  edges at the right location, so the verdict catches every one.

## Drift on edges at the right location only

| Measure | NCTC (38) | Error-free (38) | *E. coli* HiFi (3) | *E. coli* Nanopore (3) | *P. falciparum* (seeds 1 / 2 / 3) |
|---|---|---|---|---|---|
| Triangle closure, p50 / p90 (bp) | 41 / 177 | 0 / 0 | 1 / 5–6 | 33–35 / 123–135 | p90 276 / 288 / 331 |
| Triangle parity failures | 0 | 0 | 0 | 0 | 0 |
| Two-edge composed error p90 (D2, bp) | 178 (118–306) | 0 | 5–6 | 123–136 | 278 / 289 / 331 (65 triangles per seed on average) |
| Five-edge path error p50 / p90 (D3, bp) | 84 / 310 (212–484) | 0 / 0 | 7–11 (p90) | 224–247 (p90) | p90 548 / 421 / 548 |
| Five-edge paths > 500 bp | 3.5% (1.1–9.3%) | 0% | 0% | 0.3–1.8% | 12.8 / 7.5 / 12.7% |
| Judged five-edge paths per seed | 314 minimum | 172 minimum | 489–604 | 321–361 | 149 / 134 / 142 |

- On edges at the right location, **drift is real but bounded**. It grows with path length (NCTC p90 144 bp at 2 edges, 310 bp at
  5), and it is zero without sequencing errors. It is 7–11 bp at five edges on HiFi and about 230 bp on Nanopore. No strand
  error occurs once every edge is at the right location.
- The NCTC CIGAR values barely move from the D3 audit's "all edges overlapping" values (p90 311 bp at 5 edges). On NCTC the
  overlapping-but-wrong edges were too few to matter.

## Decision criterion fixed in the plan: graph drift

The criterion is NCTC five-edge paths with every edge at the right location, CIGAR truth, and at least 50 judged paths in each
seed. **0 of 38 sets have p90 > 500 bp; none is insufficient** (the fewest judged paths in any seed is 314). The criterion for
the graph or uncertainty-propagation direction is therefore **not met**. Drift on correct edges stays within one cluster gap, so
it is not a target under the plan.

| Set | 5-edge p90, seeds 1 / 2 / 3 (bp) | Judged paths per seed | Set value (mean) | > 500 bp |
|---|---|---|---|---|
| NCTC74 | 469 / 532 / 451 | 533 / 495 / 497 | 484 | no |
| NCTC86 | 411 / 428 / 486 | 460 / 486 / 508 | 442 | no |
| NCTC92 | 333 / 326 / 300 | 552 / 588 / 546 | 320 | no |
| NCTC129 | 454 / 482 / 484 | 488 / 387 / 415 | 473 | no |
| NCTC204 | 312 / 306 / 279 | 474 / 498 / 454 | 299 | no |
| NCTC235 | 415 / 339 / 332 | 526 / 520 / 526 | 362 | no |
| NCTC418 | 352 / 340 / 373 | 513 / 520 / 498 | 355 | no |
| NCTC1080 | 248 / 204 / 315 | 470 / 471 / 439 | 256 | no |
| NCTC1936 | 288 / 301 / 387 | 456 / 469 / 474 | 325 | no |
| NCTC2218 | 278 / 292 / 228 | 388 / 357 / 392 | 266 | no |
| NCTC2366 | 232 / 254 / 238 | 406 / 418 / 444 | 241 | no |
| NCTC2669 | 291 / 293 / 288 | 455 / 483 / 462 | 291 | no |
| NCTC3046 | 367 / 388 / 340 | 483 / 470 / 452 | 365 | no |
| NCTC3166 | 324 / 312 / 289 | 438 / 409 / 413 | 308 | no |
| NCTC3168 | 230 / 248 / 281 | 399 / 430 / 430 | 253 | no |
| NCTC3438 | 327 / 315 / 355 | 378 / 405 / 374 | 332 | no |
| NCTC3750 | 220 / 276 / 253 | 411 / 435 / 407 | 249 | no |
| NCTC3761 | 280 / 262 / 292 | 411 / 421 / 434 | 278 | no |
| NCTC4001 | 216 / 203 / 218 | 346 / 373 / 377 | 212 | no |
| NCTC4133 | 276 / 289 / 256 | 503 / 524 / 494 | 274 | no |
| NCTC4136 | 368 / 304 / 344 | 394 / 411 / 379 | 339 | no |
| NCTC4137 | 264 / 267 / 244 | 398 / 398 / 411 | 259 | no |
| NCTC4163 | 253 / 224 / 236 | 394 / 377 / 435 | 238 | no |
| NCTC4168 | 370 / 332 / 332 | 408 / 424 / 402 | 345 | no |
| NCTC4169 | 342 / 280 / 314 | 463 / 437 / 463 | 312 | no |
| NCTC4174 | 292 / 301 / 300 | 483 / 519 / 498 | 297 | no |
| NCTC4199 | 292 / 328 / 318 | 527 / 446 / 491 | 313 | no |
| NCTC4444 | 433 / 476 / 428 | 434 / 399 / 399 | 446 | no |
| NCTC4669 | 376 / 468 / 378 | 314 / 326 / 343 | 407 | no |
| NCTC4671 | 211 / 211 / 253 | 386 / 406 / 369 | 225 | no |
| NCTC4673 | 212 / 210 / 239 | 466 / 474 / 492 | 220 | no |
| NCTC4675 | 246 / 224 / 240 | 456 / 425 / 431 | 236 | no |
| NCTC4725 | 313 / 285 / 302 | 523 / 521 / 512 | 300 | no |
| NCTC4840 | 452 / 472 / 473 | 463 / 383 / 425 | 466 | no |
| NCTC5046 | 378 / 361 / 315 | 477 / 480 / 468 | 351 | no |
| NCTC5047 | 355 / 320 / 342 | 453 / 456 / 453 | 339 | no |
| NCTC5050 | 394 / 426 / 411 | 497 / 481 / 512 | 410 | no |
| NCTC5051 | 296 / 281 / 262 | 462 / 422 / 401 | 280 | no |

## What Stage 1 leaves to Stage 2

The edges that go wrong are overwhelmingly **false pairs** (reads that do not overlap): 8.7% of NCTC single-cluster edges,
29% of error-free ones, 35% in *P. falciparum*. Whether they cost retrieval is Stage 2's question. It waits for the pair-truth
decision (Amendment A0).
