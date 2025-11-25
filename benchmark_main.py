import argparse
import os

import scanpy as sc

import revise.benchmark as benchmark
from revise.conf.benchmark_impute_conf import BenchmarkImputeConf
from revise.conf.benchmark_seg_conf import BenchmarkSegConf
from revise.conf.benchmark_sr_conf import BenchmarkSrConf
from revise.tools.log import Logger


def main():
    parser = argparse.ArgumentParser("REVISE")
    parser.add_argument("--cfs", type=str, help="confounding factors, image_segmentation/bin2cell/spot_size/gene_panel/batch_effect/gene_dropout")
    parser.add_argument("--data_root_path", type=str, help="data root path")
    parser.add_argument("--task", type=str, help="task of benchmark")
    parser.add_argument("--sub_file_path", type=str, help="sub file path")
    parser.add_argument("--st_file", type=str, help="st file name")
    parser.add_argument("--real_st_file", type=str, help="real st file name")
    parser.add_argument("--sc_ref_file", type=str, help="single cell reference file name")
    args = parser.parse_args()

    if args.cfs == "image_segmentation":
        for seg_method in ["spot_1", "spot_2", "spot_3", "spot_4"]:
            config = BenchmarkSegConf(
                sub_file_path=args.sub_file_path,
                annotate_mode="pot",
                data_root_path=str(os.path.join(args.data_root_path, args.task)),
                result_root_path=str(os.path.join("results", args.task)),
                cell_type_col="Level1",
                confidence_col="Confidence",
                unknown_key="Unknown",
                st_file=args.st_file,
                real_st_file=args.real_st_file,
                sc_ref_file=args.sc_ref_file,
                seg_method=seg_method,
            )
            logger = Logger(name=os.path.join(config.result_dir, 'REVISE_benchmark_sp'), log_file='run.log').get_logger()
            logger.info(f"read st_file: {config.st_file_path}, real_st_file: {config.real_st_file_path}, sc_ref_file: {config.sc_ref_file_path}")
            adata_st = sc.read_h5ad(config.st_file_path)
            adata_real_st = sc.read_h5ad(config.real_st_file_path)
            adata_sc_ref = sc.read_h5ad(config.sc_ref_file_path)

            sp_svc = benchmark.SpSVC(adata_st, adata_sc_ref, config, adata_real_st, logger)
            benchmark.main(sp_svc)
    elif args.cfs == "batch_effect":
        for batch_num in [1, 2, 3, 4]:
            if batch_num == 1:
                real_st_file = "simulated_xenium.h5ad"
                sc_ref_file = "simulated_xenium.h5ad"
            elif batch_num == 2:
                real_st_file = "selected_xenium.h5ad"
                sc_ref_file = "real_sc_ref_all.h5ad"
            elif batch_num == 3:
                real_st_file = "selected_xenium.h5ad"
                sc_ref_file = "real_sc_ref_part.h5ad"
            elif batch_num == 4:
                real_st_file = "simulated_xenium.h5ad"
                sc_ref_file = "real_sc_ref_others.h5ad"
            else:
                raise NotImplementedError(f"batch_num {batch_num} not implemented")
            config = BenchmarkSrConf(
                sub_file_path=args.sub_file_path,
                annotate_mode="pot",
                data_root_path=str(os.path.join(args.data_root_path, args.task)),
                result_root_path=str(os.path.join("results", args.task)),
                cell_type_col="Level1",
                confidence_col="Confidence",
                unknown_key="Unknown",
                st_file="xenium_spot.h5ad",
                real_st_file=real_st_file,
                sc_ref_file=sc_ref_file,
                spot_size=50
            )
            logger = Logger(name=os.path.join(config.result_dir, f'REVISE_benchmark_sc_dec'),
                            log_file='run.log').get_logger()
            logger.info(f"begin run REVISE batch: {batch_num}, spot size: 50")
            logger.info(
                f"read st_file: {config.st_file_path}, real_st_file: {config.real_st_file_path}, sc_ref_file: {config.sc_ref_file_path}"
            )
            adata_st = sc.read_h5ad(config.st_file_path)
            adata_real_st = sc.read_h5ad(config.real_st_file_path)
            adata_sc_ref = sc.read_h5ad(config.sc_ref_file_path)
            sc_svc = benchmark.ScSVCSr(adata_st, adata_sc_ref, config, adata_real_st, logger)
            benchmark.main(sc_svc)
    elif args.cfs == "spot_size":
        # batch_num == 3
        real_st_file = "selected_xenium.h5ad"
        sc_ref_file = "real_sc_ref_part.h5ad"
        for spot_size in [20, 50, 100, 200]:
            config = BenchmarkSrConf(
                sub_file_path=args.sub_file_path,
                annotate_mode="pot",
                data_root_path=str(os.path.join(args.data_root_path, args.task)),
                result_root_path=str(os.path.join("results", args.task)),
                cell_type_col="Level1",
                confidence_col="Confidence",
                unknown_key="Unknown",
                st_file="xenium_spot.h5ad",
                real_st_file=real_st_file,
                sc_ref_file=sc_ref_file,
                spot_size=spot_size
            )
            logger = Logger(name=os.path.join(config.result_dir, f'REVISE_benchmark_sc_dec'),
                            log_file='run.log').get_logger()
            logger.info(f"begin run REVISE batch: 3, spot size: {spot_size}")
            logger.info(
                f"read st_file: {config.st_file_path}, real_st_file: {config.real_st_file_path}, sc_ref_file: {config.sc_ref_file_path}"
            )
            adata_st = sc.read_h5ad(config.st_file_path)
            adata_real_st = sc.read_h5ad(config.real_st_file_path)
            adata_sc_ref = sc.read_h5ad(config.sc_ref_file_path)
            sc_svc = benchmark.ScSVCSr(adata_st, adata_sc_ref, config, adata_real_st, logger)
            benchmark.main(sc_svc)
    elif args.cfs == "gene_panel":
        config = BenchmarkImputeConf(
            sub_file_path=args.sub_file_path,
            annotate_mode="pot",
            data_root_path=str(os.path.join(args.data_root_path, args.task)),
            result_root_path=str(os.path.join("results", args.task)),
            cell_type_col="Level1",
            confidence_col="Confidence",
            unknown_key="Unknown",
            st_file="Xenium.h5ad",
            real_st_file="Xenium.h5ad",
            sc_ref_file="adata_sc_all_reanno.h5ad",
        )
        logger = Logger(name=os.path.join(config.result_dir, "REVISE_benchmark_sc_impute"), log_file='run.log').get_logger()
        logger.info(f"begin run REVISE benchmark impute")
        logger.info(
            f"read st_file: {config.st_file_path}, real_st_file: {config.real_st_file_path}, sc_ref_file: {config.sc_ref_file_path}"
        )
        adata_st = sc.read_h5ad(config.st_file_path)
        adata_real_st = sc.read_h5ad(config.real_st_file_path)
        adata_sc_ref = sc.read_h5ad(config.sc_ref_file_path)
        sc_svc = benchmark.ScSVCImpute(adata_st, adata_sc_ref, config, adata_real_st, logger)
        benchmark.main(sc_svc)
    else:
        raise NotImplementedError(f"module {args.module} not implemented")


if __name__ == "__main__":
    main()
