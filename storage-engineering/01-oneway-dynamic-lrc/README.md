# One-way updates and dynamic write permissions

[Note](note/oneway.pdf) · [TeX](note/oneway.tex) · [Historical measurements](measurements/)

An ordinary write leaves priority-region parity untouched in the one-way design. Allowing reverse writes changes which losses can be repaired. Among 4,368 five-loss patterns, one-way recovered priority data in 4,200 cases and all data in 3,360. Two-way recovered priority data in 4,112 and all data in 4,032. These counts do not model correlated device failure probabilities.

The extract covers Chapter 7 and storage material from §§9.2–9.4 of paper-v3. It includes the message and support definitions. Rank and curve experiments were removed. The original three-region certificate is supplied as three.json. Its mixed-purpose generator and the old mixed static benchmark are outside this package.

## Historical AVX2 results

Ryzen 5 5600H, WSL2 Ubuntu 22.04, CPU 2, GCC 11.4. Warm arithmetic without cache flushing. At 4 KiB the one-way and two-way medians for 90% ordinary writes were 0.965 and 1.562 microseconds (3.95 and 2.44 GiB/s). Encoding reached 2.97 and 2.35 GiB/s. Four-block recovery had first-call p95 of 60.58 and 17.17 microseconds. See bench.csv for the original storage rows. These static timings were not rerun.

Historical switch medians in microseconds, pooled over mask distances (CSV distance 0)

| Size | Delta | Minimum reads | Rebuild |
|---|---:|---:|---:|
|4 KiB|1.3023671875|1.4898125|3.7471875|
|1 MiB|402.58225|423.54725|1269.17125|

The new measurements below are machine dependent. There is no disk, network, journaling, atomic mask transition, crash recovery or end-to-end durability test. Deltas are supplied. No production latency guarantee follows.

## Run

Use Linux on x86-64 with AVX2 and access to logical CPU 2. From here run `bash run_checks.sh`. The quick path is `bash run_checks.sh --bench-only`. Both regenerate plans and check them against the LF-normalized witness, validate archived timing summaries, compile with `g++ -O3 -mavx2 -std=c++17 src/switch_bench.cpp -o switch_bench`, run `./switch_bench` and `python3 src/switch_stats.py`. Outputs are temporary. The archived CSV files stay unchanged.

<details><summary>Execution transcript · Python 3.10.12, GCC 11.4.0, WSL2 Ubuntu 22.04</summary>

The initial `bash run_checks.sh` completed the following Python commands. The next comparison stopped on CRLF versus LF in the plans. After normalizing the witness, the benchmark phase was run separately. The combined command was not repeated in full.

```text
+ python3 src/storage.py
checked split
checked oneway
checked both
checked sparse
checked copy
+ python3 src/frontier.py
0 0 5 3360 4200 672 True
0 1 5 3648 4167 384 True
1 0 5 3648 4167 384 True
0 2 5 3792 4156 240 False
1 1 5 3864 4134 168 True
2 0 5 3792 4156 240 False
1 2 5 3960 4123 72 True
2 1 5 3960 4123 72 True
3 0 5 3840 4156 192 False
2 2 5 4024 4112 8 True
3 1 5 3984 4123 48 False
3 2 5 4032 4112 0 True
+ python3 src/pareto.py
28 12
47 [(0, 3360, 4200), (1, 3640, 4169), (1, 3648, 4167), (2, 3720, 4173), (2, 3736, 4169), (2, 3744, 4167), (2, 3776, 4160), (2, 3784, 4158), (2, 3792, 4156), (2, 3840, 4138), (2, 3856, 4136), (2, 3864, 4134), (3, 3600, 4212), (3, 3648, 4200), (3, 3768, 4173), (3, 3784, 4169), (3, 3792, 4167), (3, 3824, 4160), (3, 3832, 4158), (3, 3840, 4156), (3, 3856, 4142), (3, 3888, 4140), (3, 3904, 4136), (3, 3912, 4134), (3, 3920, 4129), (3, 3944, 4127), (3, 3952, 4125), (3, 3960, 4123), (4, 3688, 4181), (4, 3744, 4179), (4, 3880, 4142), (4, 3912, 4140), (4, 3928, 4136), (4, 3936, 4134), (4, 3952, 4129), (4, 3968, 4127), (4, 3976, 4125), (4, 3984, 4123), (4, 4008, 4116), (4, 4016, 4114), (4, 4024, 4112), (5, 3792, 4168), (5, 3960, 4129), (5, 3992, 4118), (5, 4016, 4116), (5, 4024, 4114), (5, 4032, 4112)]
+ python3 src/families.py
All weights agree for both reference designs and all 47 Pareto points agree at weight five.
+ python3 src/demo.py
3600 simulated 4 KiB batches checked
+ python3 src/placement.py
checked 48418 allocations and 786432 rank tests
+ python3 src/envelope.py
1 1 1 9
2 2 47 87
4 4 453 1130
8 8 3447 11369
16 16 23395 96806
+ python3 src/palette.py
packed 90 local 133
+ python3 src/general.py
(4, 1, [2], [1, 0], [0, 0]) 256 [6, 4, 13] [[208, 912, 1008], [0, 736, 1392], [0, 425, 1227], [0, 164, 716]]
(4, 1, [2], [1, 0], [0, 1]) 256 [7, 10, 22] [[388, 903, 665], [0, 643, 1097], [0, 323, 1072], [0, 101, 670]]
(4, 1, [2], [1, 0], [1, 1]) 256 [8, 17, 85] [[586, 894, 376], [0, 523, 910], [0, 230, 1007], [0, 65, 660]]
(4, 1, [1, 2], [1, 0], [0, 2]) 256 [15, 81, 194, 373] [[6792, 8008, 1323], [8496, 11417, 3354], [7032, 11982, 6861], [0, 5885, 13784]]
(4, 1, [1, 2], [1, 0], [1, 1]) 256 [14, 69, 150, 730] [[7032, 8008, 1038], [8920, 11420, 2810], [7468, 11907, 6217], [0, 5422, 13600]]
(4, 2, [1], [1, 1], [1, 0]) 256 [5, 18, 65] [[924, 924, 0], [791, 792, 1], [488, 493, 7], [202, 212, 18]]
(5, 2, [2], [1, 0], [1, 2]) 256 [16, 71, 669] [[4946, 5005, 59], [6238, 6435, 198], [5900, 6373, 543], [3840, 4677, 1220]]
(4, 2, [1, 1], [1, 1], [0, 1]) 256 [9, 26, 67, 304] [[8008, 8008, 0], [11439, 11440, 1], [12861, 12870, 9], [11404, 11440, 36]]
(3, 1, [1, 1, 0], [1], [0]) 256 [9, 28, 37] [[836, 920, 88], [564, 690, 228], [0, 108, 531], [0, 0, 444]]
masks 3 balancing (495, 2367585)
+ python3 src/workload.py
28672 115668 56
+ python3 src/nonlinear.py
65536 256 3932160 [64, 238266, 7812, 63]
+ python3 src/packing.py
[('cases', 197), ('groups', 2821), ('edges', 797244)]
+ python3 src/dualpack.py
217344 1156 65 8164
+ python3 src/width.py
9 [176, 142, 151, 2136]
+ python3 src/masks.py
{'tests': 94619, 'critical': 2655, 'labels': [0, 3, 1, 2], 'word': [0, 3, 1, 2], 'wrong': [0, 0, 0], 'correct': [0, 0, 4]}
[(4, 3, 1)] [(4, 3, 1, 2)] 6 256 161 171
[(4, 3, 1)] [(4, 3, 1, 2), (4, 3, 0, 2)] 6 4096 1410 2066
[(7, 4, 1)] [(7, 4, 1, 3)] 12 16384 12489 13030
[(6, 4, 1)] [(6, 4, 1, 2), (4, 3, 0, 2)] 12 65536 22042 31890
[(4, 3, 2)] [(4, 3, 1, 2)] 12 256 219 227
[(4, 3, 1)] [(4, 3, 2, 1)] 9 256 219 220
[(5, 4, 1)] [(5, 4, 1, 2), (5, 4, 0, 3)] 8 32768 4122 9022
[119552, 1008]
+ python3 src/check_switch.py
4 256 46 1 142 138 {'local_masks': 51, 'lines': 306, 'planes': 204, 'directions': 145} 57 6
4 1024 193 16 625 579 {'local_masks': 317, 'lines': 1902, 'planes': 1268, 'directions': 766} 65 0
8 512 50 1 304 300 {'local_masks': 82, 'lines': 4592, 'planes': 5740, 'directions': 459} 98 496
8 4096 442 1 1994 2867 {'local_masks': 458, 'lines': 19358, 'planes': 17107, 'directions': 3526} 94 0
8 32768 3585 64 21892 21510 {'local_masks': 7649, 'lines': 428344, 'planes': 535430, 'directions': 32645} 41 0
88 355
+ python3 src/greedy_switch.py
5 3 1 2 8 32 12921 []
6 4 2 1 8 8 51601 []
7 5 1 1 8 16 79241 []
8 5 1 1 10 16 1257313 [[8, 1, 5, 256], [9, 1, 7, 512]]
+ python3 src/read_gate.py
4179 {'local_masks': 17, 'lines': 1190, 'planes': 952, 'directions': 276} 4368
+ python3 src/switch_plans.py
+ python3 src/universal.py
rectangle 8 1048576 759520 256 0
all 8 262144 199399 512 0
two pools 8 262144 191920 64 0
concentrated 8 8388608 4517968 256 65280
+ python3 src/distributed.py
{'profile_cases': 26612, 'GF32': {'modulus': 37, 'spaces': 140, 'pairs': 14000, 'histogram': {14: 120, 16: 1260, 18: 4420, 20: 5940, 22: 2100, 24: 160}, 'distinct_private_sets': 9680, 'compatible_size_pairs_checked': 113340}, 'distributed': {'information': [2, 5, 8, 10, 11, 13, 14], 'reserved': [7, 1, 4], 'variable': [8, 10, 11, 13, 14], 'generator_rows': [[150, 150, 150, 150, 63, 150, 63], [150, 63, 209, 5, 150, 136, 209], [150, 136, 63, 209, 139, 250, 222]], 'checked_planes': [{'directions': [0, 1, 28, 36, 39, 50, 60, 66, 69, 76, 87, 90, 97, 108, 112, 113, 117, 124, 145, 168, 188, 198, 226, 242, 256], 'helper_differences': [144, 31, 125, 136, 209], 'vertices': [24], 'fibers': 255}, {'directions': [0, 1, 2, 4, 16, 23, 27, 53, 65, 92, 96, 121, 122, 123, 130, 134, 140, 174, 179, 184, 204, 205, 218, 222, 252, 255, 256], 'helper_differences': [22, 216, 101, 250, 222], 'vertices': [26], 'fibers': 255}], 'shared': [0, 1, 256], 'tests': [[1, 1, 2, 1, 2, 1, 2], [2, 3, 7, 11, 18, 20, 32], [1, 54, 169, 369, 681, 1199, 2048]], 'policies': 1024, 'reduced_supports': 440, 'eligible_reduced_pairs': 408084, 'old_bits': 4, 'helper_bits': 5, 'Q_linear_lower': 30, 'Q_graph_lower': 10}}
```

`bash run_checks.sh --bench-only`

```text
directed 240 delta optimal 203 bounds agree 240
paired checks passed 4096
paired checks passed 1048576
directed 240 delta optimal 203 bounds agree 240
bytes,distance_or_all,method,windows,median_us,MAD_us,p95_us
4096,0,delta,1800,1.2216093749999999,0.2622968750000001,1.911125
4096,0,minread,1800,1.229203125,0.2714453125,2.608546875
4096,0,rebuild,1800,3.4790390625,0.3957578125000001,4.83684375
4096,1,delta,480,0.9631562499999999,0.012210937499999963,1.350390625
4096,1,minread,480,0.9584609374999999,0.011273437499999928,1.354453125
4096,1,rebuild,480,3.732484375,0.6556093749999998,4.88428125
4096,2,delta,720,1.213390625,0.013296874999999986,1.84334375
4096,2,minread,720,1.2160625,0.01817187500000006,1.994265625
4096,2,rebuild,720,3.4582968750000003,0.5093984374999996,4.93875
4096,3,delta,480,1.5016875,0.01024999999999987,2.030109375
4096,3,minread,480,2.1571484375,0.27786718750000006,2.634859375
4096,3,rebuild,480,3.7363984375,0.4064765625000002,4.491359375
4096,4,delta,120,1.804375,0.007976562500000006,2.506484375
4096,4,minread,120,2.341015625,0.30651562499999985,4.087921875
4096,4,rebuild,120,3.4673671875,0.09517968749999972,4.952375
1048576,0,delta,720,412.7795,59.08749999999998,692.7665
1048576,0,minread,720,447.45574999999997,123.65024999999997,1039.967
1048576,0,rebuild,720,1294.443,229.6015,2151.239
1048576,1,delta,192,304.8695,20.842250000000007,493.162
1048576,1,minread,192,305.48325,22.670500000000004,507.4445
1048576,1,rebuild,192,1299.51475,288.33325,2375.1945
1048576,2,delta,288,381.83325,18.337500000000006,629.9225
1048576,2,minread,288,396.49850000000004,36.10875000000004,641.8
1048576,2,rebuild,288,1297.0005,196.34574999999995,2138.8405
1048576,3,delta,192,464.2825,24.980000000000047,760.25
1048576,3,minread,192,635.245,92.70125000000002,1168.7465
1048576,3,rebuild,192,1298.6635,245.4665000000001,2097.0615
1048576,4,delta,48,552.0419999999999,19.20649999999995,989.746
1048576,4,minread,48,947.203,256.41474999999997,2022.3965
1048576,4,rebuild,48,1218.8645000000001,84.77650000000017,1967.454
```

</details>
