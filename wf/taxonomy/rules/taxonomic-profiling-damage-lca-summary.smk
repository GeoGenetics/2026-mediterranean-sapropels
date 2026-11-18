from itertools import chain
from functools import reduce
from pathlib import Path
import warnings


def is_non_zero_file(fpath):
    return os.path.isfile(fpath) and os.path.getsize(fpath) > 0


def fast_flatten(input_list):
    return list(chain.from_iterable(input_list))


def get_damage_dfit_files(wildcards, indata, k, ani):
    files_dfit = expand(
        config["rdir"]
        + "/taxonomic-profiling-reassign-damage-lca/"
        + indata
        + "/k"
        + k
        + "/"
        + ani
        + "/{smp}.dfit.gz",
        smp=sample_label_read,
    )
    return files_dfit


def get_damage_agg_files(wildcards, indata, k, ani):
    files_agg = expand(
        config["rdir"]
        + "/taxonomic-profiling-reassign-damage-lca/"
        + indata
        + "/k"
        + k
        + "/"
        + ani
        + "/{smp}.stat.gz",
        smp=sample_label_read,
    )
    return files_agg


def read_damage_agg_tables(files):
    file_agg, file_dfit = files
    if is_non_zero_file(file_agg) and is_non_zero_file(file_dfit):
        try:
            smp = remove_suffix(pathlib.Path(file_dfit).stem, ".dfit")
            smp1 = remove_suffix(pathlib.Path(file_agg).stem, ".stat")
            if smp != smp1:
                # rise error
                print(f"Sample names in aggregate and dfit files do not match: {smp}")
            df_agg = pd.read_csv(file_agg, sep="\t")
            df_dfit = pd.read_csv(file_dfit, sep="\t")

            if df_agg.isnull().values.any() or df_dfit.isnull().values.any():
                print(f"Aggregate or dfit file contains NaN values. Please check.{smp}")
                return

            df_agg["label"] = sample_label_dict_read[smp]
            if df_agg.shape[0] != df_dfit.shape[0]:
                print(f"Number of rows in aggregate and dfit files do not match: {smp}")

            df_agg.rename(columns={"#taxid": "taxid"}, inplace=True)
            df_agg.rename(columns={"#taxid": "taxid"}, inplace=True)
            df_agg["taxid"] = df_agg["taxid"].astype(str)
            # try:
            #     df_dfit[["taxid", "id"]] = df_dfit["id"].str.split(":", expand=True)[
            #         [0, 1]
            #     ]
            # except ValueError:
            #     raise ValueError(
            #         f"ID column in dfit file does not contain ':' separator: {smp}"
            #     )
            #     exit(1)
            # except KeyError:
            #     raise KeyError(f"ID column in dfit file does not exist: {smp}")
            #     exit(1)
            df_dfit["taxid"] = df_dfit["taxid"].astype(str)
            df = pd.merge(
                df_agg[
                    [
                        "label",
                        "taxid",
                        "nalign",
                        "nreads",
                        "mean_rlen",
                        "var_rlen",
                        "mean_gc",
                        "var_gc",
                    ]
                ],
                df_dfit,
                on="taxid",
                how="inner",
            )
            return df
        except pd.errors.EmptyDataError:
            pass


rule taxonomic_profiling_damage_lca_summary:
    wildcard_constraints:
        indata="prefilter|standard|raw",
    input:
        dmg_agg_tables=lambda wc: get_damage_agg_files(
            wc,
            indata=wc.indata,
            k=wc.tp_bowtie2_k,
            ani=wc.read_ani,
        ),
        dmg_dfit_tables=lambda wc: get_damage_dfit_files(
            wc,
            indata=wc.indata,
            k=wc.tp_bowtie2_k,
            ani=wc.read_ani,
        ),
    output:
        dmg_agg_summary=(
            config["rdir"]
            + "/taxonomic-profiling-reassign-damage-lca/"
            + "{indata}"
            + "/k{tp_bowtie2_k}"
            + "/{read_ani}"
            + "/tp-damage.tsv.gz"
        ),
    threads: 1
    log:
        config["rdir"]
        + "/logs/taxonomic-profiling-reassign-damage-lca/"
        + "{indata}"
        + "/k{tp_bowtie2_k}"
        + "/{read_ani}"
        + "/tp-damage.log",
    benchmark:
        config["rdir"]
        +"/benchmarks/taxonomic-profiling-reassign-damage-lca/"
        +"{indata}"
        +"/k{tp_bowtie2_k}"
        +"/{read_ani}"
        +"/tp-damage.bmk"
    message:
        """--- Summarize metaDMG results."""
    run:
        files = list(
            set(list(zip(list(input.dmg_agg_tables), list(input.dmg_dfit_tables))))
        )

        dfs = map(
            lambda file: read_damage_agg_tables(file),
            files,
        )
        df = pd.concat(dfs)
        df.to_csv(
            output.dmg_agg_summary,
            sep="\t",
            compression="gzip",
            header=True,
            index=False,
        )
