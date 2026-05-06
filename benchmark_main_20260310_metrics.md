# benchmark_main.sh Metrics Snapshot

## Run setup
- Snapshot time: `2026-03-10 21:15:46 CST`
- Output root: `results_unified/benchmark_runs/rerun_20260310_1605`
- Samples: `P2CRC/cut_part1`, `P2CRC/cut_part2`, `P2CRC/cut_part3`
- Launcher logs: `0_records/P2CRC_part1/*.log`, `0_records/P2CRC_part2/*.log`, `0_records/P2CRC_part3/*.log`
- Status: all benchmark jobs completed
- Batch-effect note: this report uses the new `spot_size_batch_num` rerun outputs and excludes the legacy `1/2/3/4` directories

`NRMSE(finite)` is the mean over finite `NRMSE` values only. `Inf NRMSE` counts genes whose raw `metrics_normalized.csv` entry is infinite.

## cut_part1
| Benchmark | Genes | Mean PCC | Mean SSIM | Mean MSE | Mean NRMSE(finite) | Inf NRMSE |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| `batch_effect:20_1` | 422 | 0.9918 | 0.9954 | 0.000074 | 0.7495 | 0 |
| `batch_effect:20_2` | 407 | 0.9733 | 0.9908 | 0.000144 | 2.2542 | 3 |
| `batch_effect:20_3` | 407 | 0.9729 | 0.9906 | 0.000146 | 2.2910 | 3 |
| `batch_effect:20_4` | 407 | 0.9765 | 0.9887 | 0.000179 | 2.0699 | 0 |
| `batch_effect:50_1` | 422 | 0.8017 | 0.8761 | 0.001672 | 3.3366 | 0 |
| `batch_effect:50_2` | 407 | 0.7845 | 0.8715 | 0.001740 | 4.2898 | 3 |
| `batch_effect:50_3` | 407 | 0.7840 | 0.8713 | 0.001741 | 4.3259 | 3 |
| `batch_effect:50_4` | 407 | 0.7856 | 0.8703 | 0.001766 | 4.2927 | 0 |
| `batch_effect:100_1` | 422 | 0.5852 | 0.7249 | 0.003615 | 3.7508 | 0 |
| `batch_effect:100_2` | 407 | 0.5692 | 0.7226 | 0.003687 | 5.6732 | 2 |
| `batch_effect:100_3` | 407 | 0.5689 | 0.7226 | 0.003685 | 5.6474 | 2 |
| `batch_effect:100_4` | 407 | 0.5699 | 0.7245 | 0.003576 | 4.7541 | 0 |
| `batch_effect:150_1` | 422 | 0.4661 | 0.6268 | 0.006813 | 3.1440 | 0 |
| `batch_effect:150_2` | 407 | 0.4536 | 0.6292 | 0.006890 | 4.1788 | 4 |
| `batch_effect:150_3` | 407 | 0.4472 | 0.6320 | 0.006682 | 6.7096 | 4 |
| `batch_effect:150_4` | 407 | 0.4449 | 0.6362 | 0.006386 | 6.4168 | 0 |
| `batch_effect:200_1` | 422 | 0.3927 | 0.5492 | 0.009086 | 2.6362 | 0 |
| `batch_effect:200_2` | 407 | 0.3807 | 0.5581 | 0.009069 | 5.1171 | 3 |
| `batch_effect:200_3` | 407 | 0.3756 | 0.5670 | 0.008426 | 6.6269 | 3 |
| `batch_effect:200_4` | 407 | 0.3758 | 0.5696 | 0.008055 | 5.5522 | 0 |
| `bin2cell:bin2cell` | 422 | 0.8147 | 0.7996 | 0.002577 | 10.3386 | 0 |
| `gene_dropout` | 343 | 0.5260 | 0.6056 | 0.036655 | 4.3051 | 279 |
| `gene_panel` | 343 | 0.5260 | 0.6056 | 0.036655 | 4.3051 | 279 |
| `segmentation:seg_1` | 422 | 0.8361 | 0.8095 | 0.002460 | 9.4883 | 0 |
| `segmentation:seg_2` | 422 | 0.7769 | 0.7771 | 0.002960 | 14.9412 | 0 |
| `segmentation:seg_3` | 422 | 0.9199 | 0.9349 | 0.000484 | 2.1608 | 0 |
| `segmentation:seg_4` | 422 | 0.8078 | 0.7978 | 0.002593 | 10.2089 | 0 |
| `spot_size:20` | 407 | 0.9729 | 0.9906 | 0.000146 | 2.2910 | 3 |
| `spot_size:50` | 407 | 0.7840 | 0.8713 | 0.001741 | 4.3259 | 3 |
| `spot_size:100` | 407 | 0.5689 | 0.7226 | 0.003685 | 5.6474 | 2 |
| `spot_size:200` | 407 | 0.3756 | 0.5670 | 0.008426 | 6.6269 | 3 |

## cut_part2
| Benchmark | Genes | Mean PCC | Mean SSIM | Mean MSE | Mean NRMSE(finite) | Inf NRMSE |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| `batch_effect:20_1` | 422 | 0.9938 | 0.9955 | 0.000068 | 0.5274 | 0 |
| `batch_effect:20_2` | 407 | 0.9466 | 0.9824 | 0.000274 | 7.0256 | 5 |
| `batch_effect:20_3` | 407 | 0.9384 | 0.9760 | 0.000343 | 8.3650 | 4 |
| `batch_effect:20_4` | 407 | 0.9607 | 0.9863 | 0.000219 | 4.0097 | 3 |
| `batch_effect:50_1` | 422 | 0.8213 | 0.8690 | 0.001836 | 3.1367 | 0 |
| `batch_effect:50_2` | 407 | 0.7856 | 0.8633 | 0.001937 | 8.7980 | 5 |
| `batch_effect:50_3` | 407 | 0.7777 | 0.8598 | 0.001982 | 10.1181 | 4 |
| `batch_effect:50_4` | 407 | 0.7926 | 0.8638 | 0.001932 | 6.0699 | 3 |
| `batch_effect:100_1` | 422 | 0.5904 | 0.7096 | 0.004410 | 4.1176 | 0 |
| `batch_effect:100_2` | 407 | 0.5675 | 0.7118 | 0.004459 | 8.4218 | 5 |
| `batch_effect:100_3` | 407 | 0.5609 | 0.7117 | 0.004475 | 10.1473 | 4 |
| `batch_effect:100_4` | 407 | 0.5565 | 0.7129 | 0.004402 | 11.0098 | 1 |
| `batch_effect:150_1` | 422 | 0.4756 | 0.6240 | 0.006366 | 3.6321 | 0 |
| `batch_effect:150_2` | 407 | 0.4500 | 0.6350 | 0.006258 | 11.6114 | 5 |
| `batch_effect:150_3` | 407 | 0.4413 | 0.6377 | 0.005957 | 13.4188 | 3 |
| `batch_effect:150_4` | 407 | 0.4434 | 0.6348 | 0.006054 | 12.9324 | 0 |
| `batch_effect:200_1` | 422 | 0.4002 | 0.5540 | 0.010172 | 3.1870 | 0 |
| `batch_effect:200_2` | 407 | 0.3792 | 0.5707 | 0.010015 | 16.6477 | 4 |
| `batch_effect:200_3` | 407 | 0.3761 | 0.5746 | 0.009910 | 15.7320 | 3 |
| `batch_effect:200_4` | 407 | 0.3704 | 0.5772 | 0.009314 | 12.8742 | 0 |
| `bin2cell:bin2cell` | 422 | 0.8319 | 0.7958 | 0.002686 | 8.2174 | 0 |
| `gene_dropout` | 351 | 0.4127 | 0.6014 | 0.037848 | 3.0116 | 281 |
| `gene_panel` | 351 | 0.4127 | 0.6014 | 0.037848 | 3.0116 | 281 |
| `segmentation:seg_1` | 422 | 0.8432 | 0.8024 | 0.002651 | 7.3381 | 0 |
| `segmentation:seg_2` | 422 | 0.7885 | 0.7697 | 0.003074 | 13.1902 | 0 |
| `segmentation:seg_3` | 422 | 0.9215 | 0.9302 | 0.000564 | 1.8294 | 0 |
| `segmentation:seg_4` | 422 | 0.8207 | 0.7892 | 0.002724 | 7.7897 | 0 |
| `spot_size:20` | 407 | 0.9384 | 0.9760 | 0.000343 | 8.3650 | 4 |
| `spot_size:50` | 407 | 0.7777 | 0.8598 | 0.001982 | 10.1181 | 4 |
| `spot_size:100` | 407 | 0.5609 | 0.7117 | 0.004475 | 10.1473 | 4 |
| `spot_size:200` | 407 | 0.3761 | 0.5746 | 0.009910 | 15.7320 | 3 |

## cut_part3
| Benchmark | Genes | Mean PCC | Mean SSIM | Mean MSE | Mean NRMSE(finite) | Inf NRMSE |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| `batch_effect:20_1` | 422 | 0.9889 | 0.9930 | 0.000094 | 1.0005 | 0 |
| `batch_effect:20_2` | 407 | 0.9759 | 0.9900 | 0.000152 | 2.0631 | 4 |
| `batch_effect:20_3` | 407 | 0.9695 | 0.9877 | 0.000175 | 5.8387 | 3 |
| `batch_effect:20_4` | 407 | 0.9703 | 0.9877 | 0.000165 | 3.1867 | 0 |
| `batch_effect:50_1` | 422 | 0.7535 | 0.8463 | 0.001861 | 4.0722 | 0 |
| `batch_effect:50_2` | 407 | 0.7427 | 0.8432 | 0.001914 | 4.6676 | 4 |
| `batch_effect:50_3` | 407 | 0.7362 | 0.8404 | 0.001934 | 5.3751 | 4 |
| `batch_effect:50_4` | 407 | 0.7329 | 0.8398 | 0.001931 | 6.8439 | 0 |
| `batch_effect:100_1` | 422 | 0.4843 | 0.6719 | 0.005025 | 4.0758 | 0 |
| `batch_effect:100_2` | 407 | 0.4737 | 0.6710 | 0.005370 | 5.0206 | 4 |
| `batch_effect:100_3` | 407 | 0.4680 | 0.6719 | 0.005328 | 8.2638 | 4 |
| `batch_effect:100_4` | 407 | 0.4609 | 0.6756 | 0.004997 | 8.6036 | 0 |
| `batch_effect:150_1` | 422 | 0.3617 | 0.5670 | 0.010330 | 3.1155 | 0 |
| `batch_effect:150_2` | 407 | 0.3539 | 0.5681 | 0.010946 | 5.6245 | 4 |
| `batch_effect:150_3` | 407 | 0.3437 | 0.5802 | 0.010418 | 9.5261 | 4 |
| `batch_effect:150_4` | 407 | 0.3409 | 0.5846 | 0.010119 | 9.0345 | 0 |
| `batch_effect:200_1` | 422 | 0.2923 | 0.4748 | 0.017472 | 2.4754 | 0 |
| `batch_effect:200_2` | 407 | 0.2865 | 0.4907 | 0.017096 | 5.4538 | 4 |
| `batch_effect:200_3` | 407 | 0.2833 | 0.4990 | 0.016281 | 4.9754 | 4 |
| `batch_effect:200_4` | 407 | 0.2774 | 0.5169 | 0.014494 | 9.2795 | 0 |
| `bin2cell:bin2cell` | 422 | 0.7733 | 0.7466 | 0.003363 | 12.7487 | 0 |
| `gene_dropout` | 344 | 0.3388 | 0.5886 | 0.047278 | 2.9055 | 288 |
| `gene_panel` | 344 | 0.3388 | 0.5886 | 0.047278 | 2.9055 | 288 |
| `segmentation:seg_1` | 422 | 0.7974 | 0.7516 | 0.003263 | 13.6427 | 0 |
| `segmentation:seg_2` | 422 | 0.7233 | 0.7292 | 0.003552 | 22.3218 | 0 |
| `segmentation:seg_3` | 422 | 0.9201 | 0.9499 | 0.000401 | 2.5300 | 0 |
| `segmentation:seg_4` | 422 | 0.7635 | 0.7450 | 0.003379 | 12.7922 | 0 |
| `spot_size:20` | 407 | 0.9695 | 0.9877 | 0.000175 | 5.8387 | 3 |
| `spot_size:50` | 407 | 0.7362 | 0.8404 | 0.001934 | 5.3751 | 4 |
| `spot_size:100` | 407 | 0.4680 | 0.6719 | 0.005328 | 8.2638 | 4 |
| `spot_size:200` | 407 | 0.2833 | 0.4990 | 0.016281 | 4.9754 | 4 |

## Quick observations
- Best batch-effect run overall: `cut_part2 / batch_effect:20_1` with mean `PCC=0.9938` and `SSIM=0.9955`.
- Best segmentation run overall: `cut_part2 / segmentation:seg_3` with mean `PCC=0.9215` and `SSIM=0.9302`.
- The new batch-effect rerun confirms strong spot-size sensitivity: within each part, `20 -> 50 -> 100 -> 150 -> 200` generally degrades `PCC/SSIM` and raises `MSE`.
- `gene_panel` and `gene_dropout` produced identical aggregate metrics within each part in this rerun.
- `cut_part3` remains the hardest sample overall: its batch-effect, bin2cell, and segmentation scores are consistently below `cut_part1/cut_part2` except for the best `seg_3` case.
- The rerun root uses task-level `run.log` files and does not contain duplicate `artifacts/` or `metrics/` directories.
