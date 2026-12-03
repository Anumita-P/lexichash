| method | reads | CPU-min | wall-min | peak memory (MB) |
|---|---|---|---|---|
| cpp | 10000 | 6.7 | 6.7 | 322 |
| cpp | 30000 | 20.1 | 20.1 | 897 |
| cpp | 50000 | 33.3 | 33.4 | 1677 |
| cpp | 70000 | 46.5 | 46.6 | 2056 |
| cpp | 90000 | 59.9 | 71.7 | 3103 |
| cpp | 113378 | 75.6 | 75.8 | 3919 |
| cpp | 126620 | 84.4 | 84.8 | 4444 |
| py_lexichash | 10000 | 7.3 | 8.9 | 492 |
| py_lexichash | 30000 | 23.4 | 23.5 | 1090 |
| py_lexichash | 50000 | 36.9 | 36.9 | 1685 |
| py_lexichash | 70000 | 51.9 | 52.2 | 2349 |
| py_lexichash | 90000 | 70.2 | 70.3 | 3107 |
| py_lexichash | 113378 | 89.0 | 89.8 | 4064 |
| py_lexichash | 126620 | 98.1 | 98.2 | 4565 |

Thread / process scaling (wall time; same reads, same seed; 1 = the 1-CPU run of the same size):

| method | threads | reads | wall-min | speed-up | efficiency | CPU-min | peak memory (MB) |
|---|---|---|---|---|---|---|---|
| cpp | 1 | 126620 | 84.8 | 1.00 | 1.00 | 84.4 | 4444 |
| cpp | 4 | 126620 | 23.3 | 3.64 | 0.91 | 87.2 | 3839 |
| cpp | 8 | 126620 | 12.2 | 6.97 | 0.87 | 88.0 | 3688 |
| cpp | 16 | 126620 | 6.3 | 13.45 | 0.84 | 89.1 | 3736 |
| cpp | 40 | 126620 | 3.1 | 27.54 | 0.69 | 91.6 | 4010 |
| py_lexichash | 1 | 126620 | 98.2 | 1.00 | 1.00 | 98.1 | 4565 |
| py_lexichash | 4 | 126620 | 24.4 | 4.03 | 1.01 | 94.9 | 4574 |
| py_lexichash | 8 | 126620 | 12.8 | 7.66 | 0.96 | 95.4 | 4639 |
| py_lexichash | 16 | 126620 | 6.7 | 14.62 | 0.91 | 98.5 | 4633 |
| py_lexichash | 40 | 126620 | 2.7 | 35.84 | 0.90 | 95.2 | 4618 |

Paper, full set, one CPU: LexicHash (Python) 100.1 CPU-min / 515.7 MB; MinHash 339.3 CPU-min / 1.95 GB.
