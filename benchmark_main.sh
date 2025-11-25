data_root_path="/inspire/ssd/project/sais-lifescience/public/wuyushuai/data/Sim2Real-ST"

python benchmark_main.py --cfs image_segmentation --data_root_path ${data_root_path} --task seg --sub_file_path P2CRC/cut_part2

python benchmark_main.py --cfs spot_size --data_root_path ${data_root_path} --task spot --sub_file_path P2CRC/cut_part1

python benchmark_main.py --svc gene_panel --data_root_path ${data_root_path} --task imputation --sub_file_path P2CRC/cut_part1