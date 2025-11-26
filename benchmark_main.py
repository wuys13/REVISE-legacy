import argparse
import os

import scanpy as sc

import revise.benchmark as benchmark
from revise.conf.benchmark_impute_conf import BenchmarkImputeConf
from revise.conf.benchmark_seg_conf import BenchmarkSegConf
from revise.conf.benchmark_sr_conf import BenchmarkSrConf
from revise.tools.log import Logger


# base settings based on Sim2Real-ST benchmark: can be modified according to your needs
seg_methods = ["seg_1", "seg_2", "seg_3", "seg_4"]
bin2cell_methods = ["bin2cell"]
batch_nums = [1, 2, 3, 4]
spot_sizes = [20, 50, 100, 200]


def get_args():
    parser = argparse.ArgumentParser("REVISE")
    parser.add_argument("--cf", type=str, help="confounding factors, segmentation/bin2cell/batch_effect/spot_size/gene_panel/gene_dropout")
    parser.add_argument("--raw_data_path", type=str, help="data root path")
    parser.add_argument("--sample_name", type=str, help="sub file path")
    parser.add_argument("--task", type=str, help="task of benchmark")

    parser.add_argument("--st_file", type=str, help="st file name")
    parser.add_argument("--gt_svc_file", type=str, help="ground truth svc file name: raw Xenium")
    parser.add_argument("--sc_ref_file", type=str, help="single cell reference file name")
    parser.add_argument("--save_path", default="results", type=str, help="save path")
    parser.add_argument("--log_path", default="logs", type=str, help="save path")
    args = parser.parse_args()


def run_benchmark(args, config, log_file):
    logger = Logger(name = log_file, log_file = log_file).get_logger()
    logger.info(f"read st_file: {config.st_file_path}, gt_svc_file: {config.gt_svc_file_path}, sc_ref_file: {config.sc_ref_file_path}")

    adata_st = sc.read_h5ad(config.st_file_path)
    adata_real_st = sc.read_h5ad(config.gt_svc_file_path)
    adata_sc_ref = sc.read_h5ad(config.sc_ref_file_path)

    if args.cf == "segmentation" or args.cf == "bin2cell": # sp-svc
        svc = benchmark.SpSVC(adata_st, adata_sc_ref, config, adata_real_st, logger)
    elif args.cf == "batch_effect" or args.cf == "spot_size":
        svc = benchmark.ScSVCSr(adata_st, adata_sc_ref, config, adata_real_st, logger)
    elif args.cf == "gene_panel" or args.cf == "gene_dropout":
        svc = benchmark.ScSVCImpute(adata_st, adata_sc_ref, config, adata_real_st, logger)
    else:
        raise ValueError(f"{args.cf} is not supported")

    logger.info(f"Starting {args.cf} benchmark ------------------------------------------")
    benchmark.main(svc)
    logger.info(f"Finished {args.cf} benchmark ------------------------------------------")



def main(args):
    if args.cf == "segmentation":
        for seg_method in seg_methods:
            config = BenchmarkSegConf(
                sample_name=args.sample_name,
                annotate_mode="pot",
                raw_data_path=str(os.path.join(args.raw_data_path, args.task)),
                result_root_path=str(os.path.join(args.save_path, args.task)),
                cell_type_col="Level1",
                confidence_col="Confidence",
                unknown_key="Unknown",
                st_file=args.st_file,
                gt_svc_file=args.gt_svc_file,
                sc_ref_file=args.sc_ref_file,
                seg_method=seg_method,
            )
            log_dir = os.path.join(args.log_path, args.task, args.sample_name)
            os.makedirs(log_dir, exist_ok=True)
            log_file = os.path.join(log_dir, f'{seg_method}.log')
            run_benchmark(args, config, log_file)

    if args.cf == "bin2cell":
        for seg_method in bin2cell_methods:
            config = BenchmarkSegConf(
                sample_name=args.sample_name,
                annotate_mode="pot",
                raw_data_path=str(os.path.join(args.raw_data_path, args.task)),
                result_root_path=str(os.path.join(args.save_path, args.task)),
                cell_type_col="Level1",
                confidence_col="Confidence",
                unknown_key="Unknown",
                st_file=args.st_file,
                gt_svc_file=args.gt_svc_file,
                sc_ref_file=args.sc_ref_file,
                seg_method=seg_method,
            )
            log_dir = os.path.join(args.log_path, args.task, args.sample_name)
            os.makedirs(log_dir, exist_ok=True)
            log_file = os.path.join(log_dir, f'{seg_method}.log')
            run_benchmark(args, log_file)
            
    elif args.cf == "batch_effect":
        spot_size = 50 # can be set to everyone in spot_size_list
        for batch_num in batch_nums:
            if batch_num == 0: # simulation
                logger.info("simulation")
                gt_svc_file = "simulated_xenium.h5ad"
                sc_ref_file = "simulated_xenium.h5ad"
            elif batch_num == 1: # real data, same ref
                logger.info("real data, same ref")
                gt_svc_file = "selected_xenium.h5ad"
                sc_ref_file = "selected_xenium.h5ad"
            elif batch_num == 2: # real data, pair ref
                logger.info("real data, pair patient with part cell types")
                gt_svc_file = "selected_xenium.h5ad"
                sc_ref_file = "real_sc_ref_part.h5ad"
            elif batch_num == 3: # real data, other patient ref
                logger.info("real data, pair ref with all sc")
                gt_svc_file = "selected_xenium.h5ad"
                sc_ref_file = "real_sc_ref_all.h5ad"
            elif batch_num == 4: # real data, other patient ref
                logger.info("real data, other patient ref")
                gt_svc_file = "selected_xenium.h5ad"
                sc_ref_file = "real_sc_ref_others.h5ad"
            else:
                raise NotImplementedError(f"batch_num {batch_num} not implemented")
            config = BenchmarkSrConf(
                sample_name=args.sample_name,
                annotate_mode="pot",
                raw_data_path=str(os.path.join(args.raw_data_path, args.task)),
                result_root_path=str(os.path.join(args.save_path, args.task)),
                cell_type_col="Level1",
                confidence_col="Confidence",
                unknown_key="Unknown",
                st_file="xenium_spot.h5ad",
                gt_svc_file=gt_svc_file,
                sc_ref_file=sc_ref_file,
                spot_size=spot_size
            )
            log_dir = os.path.join(args.log_path, args.task, args.sample_name)
            os.makedirs(log_dir, exist_ok=True)
            log_file = os.path.join(log_dir, f'{spot_size}_{batch_num}.log')
            run_benchmark(args, log_file)

    elif args.cf == "spot_size":
        batch_num == 3 # the most realistic setting
        gt_svc_file = "selected_xenium.h5ad"
        sc_ref_file = "real_sc_ref_all.h5ad"

        for spot_size in spot_sizes:
            config = BenchmarkSrConf(
                sample_name=args.sample_name,
                annotate_mode="pot",
                raw_data_path=str(os.path.join(args.raw_data_path, args.task)),
                result_root_path=str(os.path.join(args.save_path, args.task)),
                cell_type_col="Level1",
                confidence_col="Confidence",
                unknown_key="Unknown",
                st_file="xenium_spot.h5ad",
                gt_svc_file=gt_svc_file,
                sc_ref_file=sc_ref_file,
                spot_size=spot_size
            )
            log_dir = os.path.join(args.log_path, args.task, args.sample_name)
            os.makedirs(log_dir, exist_ok=True)
            log_file = os.path.join(log_dir, f'{spot_size}_{batch_num}.log')
            run_benchmark(args, log_file)

    elif args.cf == "gene_panel":

        st_file = "selected_xenium.h5ad"
        gt_svc_file = "selected_xenium.h5ad"
        sc_ref_file = "real_sc_ref_all.h5ad"

        config = BenchmarkImputeConf(
            sample_name=args.sample_name,
            annotate_mode="pot",
            raw_data_path=str(os.path.join(args.raw_data_path, args.task)),
            result_root_path=str(os.path.join(args.save_path, args.task)),
            cell_type_col="Level1",
            confidence_col="Confidence",
            unknown_key="Unknown",
            st_file=st_file,
            gt_svc_file=gt_svc_file,
            sc_ref_file=sc_ref_file,
        )
        log_dir = os.path.join(args.log_path, args.task, args.sample_name)
        os.makedirs(log_dir, exist_ok=True)
        log_file = os.path.join(log_dir, f'{args.cf}.log')
        run_benchmark(args, log_file)
    
    elif args.cf == "gene_dropout":

        st_file = "selected_xenium.h5ad"
        gt_svc_file = "selected_xenium.h5ad"
        sc_ref_file = "real_sc_ref_all.h5ad"

        config = BenchmarkImputeConf(
            sample_name=args.sample_name,
            annotate_mode="pot",
            raw_data_path=str(os.path.join(args.raw_data_path, args.task)),
            result_root_path=str(os.path.join(args.save_path, args.task)),
            cell_type_col="Level1",
            confidence_col="Confidence",
            unknown_key="Unknown",
            st_file=st_file,
            gt_svc_file=gt_svc_file,
            sc_ref_file=sc_ref_file,
        )
        log_dir = os.path.join(args.log_path, args.task, args.sample_name)
        os.makedirs(log_dir, exist_ok=True)
        log_file = os.path.join(log_dir, f'{args.cf}.log')
        run_benchmark(args, log_file)

    else:
        raise NotImplementedError(f"config confounding factor {args.cf} not implemented ...")


if __name__ == "__main__":
    args = get_args()
    print(args)
    main(args)
    print("Done: ", args.cf)