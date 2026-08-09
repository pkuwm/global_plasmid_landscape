#!/usr/bin/env python3
import argparse
import re
import numpy as np
import pandas as pd


def parse_args():
    parser = argparse.ArgumentParser(
        description="Plasmid Risk Assessment Framework (PRAF) with family-size confidence adjustment."
    )

    parser.add_argument(
        "--input",
        required=True,
        help="Input plasmid-level metadata table in TSV format."
    )

    parser.add_argument(
        "--highrisk_arg_list",
        required=True,
        help="One-column file containing high-risk ARG names, one ARG per line."
    )

    parser.add_argument(
        "--out_prefix",
        default="PRAF",
        help="Output prefix."
    )

    parser.add_argument(
        "--recent_year",
        type=int,
        default=2015,
        help="Cutoff year for recent expansion."
    )

    parser.add_argument(
        "--min_family_size",
        type=int,
        default=10,
        help=(
            "Family size reaching full confidence. "
            "Families below this threshold are not filtered, "
            "but their PRAF scores are down-weighted."
        )
    )

    parser.add_argument(
        "--high_score_cutoff",
        type=float,
        default=0.70,
        help="PRAF score cutoff for High-risk classification."
    )

    parser.add_argument(
        "--medium_score_cutoff",
        type=float,
        default=0.40,
        help="PRAF score cutoff for Medium-risk classification."
    )

    parser.add_argument(
        "--highrisk_match_mode",
        choices=["exact", "normalized", "substring"],
        default="exact",
        help=(
            "How to match high-risk ARGs. "
            "exact: exact string match; "
            "normalized: ignore case and symbols such as -, _, space; "
            "substring: high-risk ARG can be substring of detected ARG. "
            "Default: normalized."
        )
    )

    parser.add_argument(
        "--size_weight_mode",
        choices=["log", "sqrt", "linear", "none"],
        default="log",
        help=(
            "Family-size confidence weighting method. "
            "log: log10(n+1)/log10(min_family_size+1), recommended; "
            "sqrt: sqrt(n/min_family_size); "
            "linear: n/min_family_size; "
            "none: no family-size down-weighting. "
            "Default: log."
        )
    )

    return parser.parse_args()


def clean_missing(x):
    if pd.isna(x):
        return ""
    x = str(x).strip()
    if x in [
        "",
        "-",
        "NA",
        "NaN",
        "nan",
        "None",
        "none",
        "unknown",
        "Unknown",
        "UNKNOWN",
        "NULL",
        "null"
    ]:
        return ""
    return x


def has_value(x):
    x = clean_missing(x)
    return int(x != "")


def split_items(x):
    """
    Split ARG / replicon / MOB list.
    Supported separators: comma, semicolon, vertical bar.
    """
    x = clean_missing(x)
    if x == "":
        return []

    return [
        i.strip()
        for i in re.split(r"[;,|]", x)
        if i.strip() and i.strip() not in ["-", "NA", "nan", "None", "none"]
    ]


def normalize_arg_name(x):
    """
    Normalize ARG names for robust matching.

    Examples:
    blaCTX-M-33    -> blactxm33
    bla_CTX-M_33  -> blactxm33
    CTX-M-33      -> ctxm33
    """
    x = clean_missing(x).lower()
    x = re.sub(r"[^a-z0-9]", "", x)
    return x


def load_highrisk_args(path):
    """
    Load one-column high-risk ARG list.

    Return:
    highrisk_raw_set:
        lower-case original ARG names.
    highrisk_norm_set:
        normalized ARG names.
    """
    raw_set = set()
    norm_set = set()

    with open(path, "r") as f:
        for line in f:
            line = line.strip()

            if not line or line.startswith("#"):
                continue

            # Skip possible header.
            if line.lower() in [
                "arg",
                "gene",
                "args",
                "highrisk_arg",
                "high-risk_arg",
                "high_risk_arg",
                "high-risk args",
                "high risk args"
            ]:
                continue

            raw = clean_missing(line)
            if raw == "":
                continue

            raw_set.add(raw.lower())
            norm_set.add(normalize_arg_name(raw))

    if len(raw_set) == 0:
        raise ValueError(f"No valid high-risk ARG names found in: {path}")

    print(f"[INFO] Loaded high-risk ARGs: {len(raw_set)}")

    return raw_set, norm_set


def is_highrisk_arg_one(arg_name, highrisk_raw_set, highrisk_norm_set, match_mode="normalized"):
    """
    Judge whether one ARG is high-risk.
    """
    arg = clean_missing(arg_name)
    if arg == "":
        return False

    arg_lower = arg.lower()
    arg_norm = normalize_arg_name(arg)

    if match_mode == "exact":
        return arg_lower in highrisk_raw_set

    if match_mode == "normalized":
        return arg_norm in highrisk_norm_set

    if match_mode == "substring":
        if arg_norm in highrisk_norm_set:
            return True

        for hr in highrisk_norm_set:
            if hr and hr in arg_norm:
                return True

        return False

    return False


def contains_highrisk_arg(arg_list_string, highrisk_raw_set, highrisk_norm_set, match_mode="normalized"):
    """
    Whether arg_list contains at least one high-risk ARG.
    """
    args = split_items(arg_list_string)

    if len(args) == 0:
        return 0

    for a in args:
        if is_highrisk_arg_one(a, highrisk_raw_set, highrisk_norm_set, match_mode):
            return 1

    return 0


def count_highrisk_arg_subtypes(arg_list_string, highrisk_raw_set, highrisk_norm_set, match_mode="normalized"):
    """
    Count unique high-risk ARG subtypes in one plasmid.
    """
    args = split_items(arg_list_string)

    if len(args) == 0:
        return 0

    highrisk = []

    for a in args:
        if is_highrisk_arg_one(a, highrisk_raw_set, highrisk_norm_set, match_mode):
            if match_mode == "exact":
                highrisk.append(a.lower())
            else:
                highrisk.append(normalize_arg_name(a))

    return len(set(highrisk))


def get_highrisk_arg_names(arg_list_string, highrisk_raw_set, highrisk_norm_set, match_mode="normalized"):
    """
    Return matched high-risk ARG names from one plasmid.
    """
    args = split_items(arg_list_string)
    out = []

    for a in args:
        if is_highrisk_arg_one(a, highrisk_raw_set, highrisk_norm_set, match_mode):
            out.append(a)

    return out


def shannon(values):
    values = [clean_missing(v) for v in values if clean_missing(v) != ""]

    if len(values) == 0:
        return 0.0

    counts = pd.Series(values).value_counts()
    p = counts / counts.sum()

    return float(-(p * np.log(p)).sum())


def rank_normalize(series):
    """
    Rank-based normalization to 0-1.
    More robust than min-max normalization for skewed biological data.
    """
    s = pd.Series(series).astype(float)

    if s.notna().sum() <= 1:
        return pd.Series(np.zeros(len(s)), index=s.index)

    ranks = s.rank(method="average", na_option="bottom")

    return (ranks - 1) / (len(s) - 1)


def winsorized_minmax_log(series, lower_quantile=0.01, upper_quantile=0.99):
    s = pd.Series(series).astype(float)
    
    s_valid = s.dropna()
    if len(s_valid) <= 1:
        return pd.Series(np.zeros(len(s)), index=s.index)
    
    log_vals = np.log10(s_valid + 1)
    
    lower = log_vals.quantile(lower_quantile)
    upper = log_vals.quantile(upper_quantile)
    
    if lower == upper:
        return pd.Series(np.zeros(len(s)), index=s.index)
    
    clipped = log_vals.clip(lower, upper)
    
    normalized = (clipped - lower) / (upper - lower)
    
    result = pd.Series(np.nan, index=s.index)
    result.loc[normalized.index] = normalized
    
    return result

def family_size_confidence_weight(n, min_family_size=20, mode="log"):
    """
    Down-weight PRAF score for small families.

    n >= min_family_size:
        weight = 1

    n < min_family_size:
        weight < 1

    Recommended:
        mode = "log"

    Example when min_family_size = 20:
        n = 1   -> ~0.23
        n = 5   -> ~0.59
        n = 10  -> ~0.79
        n >= 20 -> 1.00
    """
    n = float(n)

    if min_family_size <= 1:
        return 1.0

    if mode == "none":
        return 1.0

    if n >= min_family_size:
        return 1.0

    if n <= 0:
        return 0.0

    if mode == "log":
        w = np.log10(n + 1) / np.log10(min_family_size + 1)

    elif mode == "sqrt":
        w = np.sqrt(n / min_family_size)

    elif mode == "linear":
        w = n / min_family_size

    else:
        raise ValueError(f"Unknown size_weight_mode: {mode}")

    return float(min(1.0, max(0.0, w)))


def top_nonmissing(values, limit):
    values = [clean_missing(v) for v in values if clean_missing(v) != ""]

    if len(values) == 0:
        return ""

    return ";".join(
        pd.Series(values).value_counts().head(limit).index.astype(str)
    )


def transfer_score(x):
    """
    Mobility score for plasmid transfer type.

    C / conjugative      -> 1.0
    M / mobilizable      -> 0.6
    C-lost               -> 0.5
    N / non-mobilizable  -> 0.1
    unknown              -> 0.3
    """
    x = clean_missing(x).lower()

    if x in ["conjugative", "c", "conj", "conjugal"]:
        return 1.0

    if x in ["mobilizable", "mobilisable", "m", "mob"]:
        return 0.6

    if x in ["c-lost", "clost", "conjugative-lost", "conjugative_lost"]:
        return 0.5

    if x in [
        "non-mobilizable",
        "nonmobilizable",
        "non-mobilisable",
        "nonmobilisable",
        "n",
        "none",
        "non-conjugative",
        "non_conjugative"
    ]:
        return 0.1

    return 0.3


def is_hospital_source(row):
    """
    Hospital-associated source detection.
    Modify keywords according to your metadata vocabulary.
    """
    text = " ".join([
        clean_missing(row.get("ecosystem", "")),
        clean_missing(row.get("source_detail", "")),
        clean_missing(row.get("sample_source", ""))
    ]).lower()

    keywords = [
        "hospital",
        "clinical",
        "patient",
        "icu",
        "ward",
        "blood",
        "sputum",
        "urine",
        "infection",
        "wound",
        "surveillance",
        "healthcare",
        "health-care",
        "clinic"
    ]

    return int(any(k in text for k in keywords))


def main():
    args = parse_args()

    if args.medium_score_cutoff >= args.high_score_cutoff:
        raise ValueError("--medium_score_cutoff must be lower than --high_score_cutoff")

    highrisk_raw_set, highrisk_norm_set = load_highrisk_args(args.highrisk_arg_list)

    df = pd.read_csv(args.input, sep="\t", dtype=str)

    required_cols = [
        "plasmid_id",
        "family_id",
        "genus",
        "species",
        "ecosystem",
        "year",
        "transfer_type",
        "MOB",
        "T4SS",
        "arg_count",
        "mobile_arg_count",
        "arg_subtype_count",
        "arg_list"
    ]

    missing_cols = [c for c in required_cols if c not in df.columns]

    if missing_cols:
        raise ValueError(f"Missing required columns: {missing_cols}")

    optional_cols = [
        "source_detail",
        "sample_source",
        "replicon"
    ]

    for c in optional_cols:
        if c not in df.columns:
            df[c] = ""

    text_cols = [
        "plasmid_id",
        "family_id",
        "genus",
        "species",
        "ecosystem",
        "source_detail",
        "sample_source",
        "transfer_type",
        "MOB",
        "T4SS",
        "arg_list",
        "replicon"
    ]

    for c in text_cols:
        df[c] = df[c].apply(clean_missing)

    df = df[df["family_id"] != ""].copy()

    if df.empty:
        raise ValueError("No valid family_id values remained after removing missing family assignments.")

    for c in ["arg_count", "mobile_arg_count", "arg_subtype_count", "year"]:
        df[c] = pd.to_numeric(df[c], errors="coerce")

    df["transfer_score"] = df["transfer_type"].apply(transfer_score)
    df["has_MOB"] = df["MOB"].apply(has_value)
    df["has_T4SS"] = df["T4SS"].apply(has_value)

    df["has_highrisk_arg"] = df["arg_list"].apply(
        lambda x: contains_highrisk_arg(
            x,
            highrisk_raw_set,
            highrisk_norm_set,
            args.highrisk_match_mode
        )
    )

    df["n_highrisk_arg_subtypes"] = df["arg_list"].apply(
        lambda x: count_highrisk_arg_subtypes(
            x,
            highrisk_raw_set,
            highrisk_norm_set,
            args.highrisk_match_mode
        )
    )

    df["matched_highrisk_args"] = df["arg_list"].apply(
        lambda x: ";".join(
            get_highrisk_arg_names(
                x,
                highrisk_raw_set,
                highrisk_norm_set,
                args.highrisk_match_mode
            )
        )
    )

    df["is_human"] = df["ecosystem"].fillna("").str.lower().eq("human").astype(int)
    df["is_wastewater"] = df["ecosystem"].fillna("").str.lower().eq("wastewater").astype(int)
    df["is_hospital"] = df.apply(is_hospital_source, axis=1)

    results = []

    for fid, g in df.groupby("family_id"):
        # Important:
        # Do NOT filter small families.
        # All families are scored.
        # Small families are down-weighted later by family_size_confidence.

        years = g["year"].dropna()

        if len(years) > 0:
            year_span = int(years.max() - years.min() + 1)
            n_recent = int((years >= args.recent_year).sum())
            n_before = int((years < args.recent_year).sum())
            recent_growth = (n_recent + 1) / (n_before + 1)
        else:
            year_span = 0
            recent_growth = 0

        n_plasmids = len(g)

        genus_values = [clean_missing(x) for x in g["genus"]]
        species_values = [clean_missing(x) for x in g["species"]]
        ecosystem_values = [clean_missing(x) for x in g["ecosystem"]]

        highrisk_args_family = [
            i
            for x in g["matched_highrisk_args"]
            for i in split_items(x)
        ]

        all_args_family = [
            i
            for x in g["arg_list"]
            for i in split_items(x)
        ]

        all_replicons_family = [
            i
            for x in g["replicon"]
            for i in split_items(x)
        ]

        out = {
            "family_id": fid,
            "n_plasmids": n_plasmids,

            "n_genus": len(set([x for x in genus_values if x != ""])),
            "n_species": len(set([x for x in species_values if x != ""])),
            "n_ecosystem": len(set([x for x in ecosystem_values if x != ""])),

            "genus_shannon": shannon(genus_values),
            "ecosystem_shannon": shannon(ecosystem_values),

            "mean_arg_count": g["arg_count"].mean(skipna=True),
            "mean_mobile_arg_count": g["mobile_arg_count"].mean(skipna=True),
            "mean_arg_subtype_count": g["arg_subtype_count"].mean(skipna=True),

            "transfer_score_mean": g["transfer_score"].mean(),
            "MOB_positive_rate": g["has_MOB"].mean(),
            "T4SS_positive_rate": g["has_T4SS"].mean(),

            "human_rate": g["is_human"].mean(),
            "hospital_rate": g["is_hospital"].mean(),
            "wastewater_rate": g["is_wastewater"].mean(),

            "highrisk_arg_positive_rate": g["has_highrisk_arg"].mean(),
            "n_highrisk_arg_subtypes": g["n_highrisk_arg_subtypes"].sum(),

            "year_span": year_span,
            "recent_growth": recent_growth,

            "top_genera": top_nonmissing(g["genus"], limit=5),
            "top_ecosystems": top_nonmissing(g["ecosystem"], limit=5),

            "top_replicons": ";".join(
                pd.Series(all_replicons_family)
                .value_counts()
                .head(5)
                .index.astype(str)
            ) if len(all_replicons_family) > 0 else "",

            "top_args": ";".join(
                pd.Series(all_args_family)
                .value_counts()
                .head(10)
                .index.astype(str)
            ) if len(all_args_family) > 0 else "",

            "top_highrisk_args": ";".join(
                pd.Series(highrisk_args_family)
                .value_counts()
                .head(10)
                .index.astype(str)
            ) if len(highrisk_args_family) > 0 else ""
        }

        results.append(out)

    fam = pd.DataFrame(results)

    if fam.empty:
        raise ValueError("No families remained. Check family_id values.")

    numeric_fill_zero_cols = [
        "mean_arg_count",
        "mean_mobile_arg_count",
        "mean_arg_subtype_count",
        "transfer_score_mean",
        "MOB_positive_rate",
        "T4SS_positive_rate",
        "human_rate",
        "hospital_rate",
        "wastewater_rate",
        "highrisk_arg_positive_rate",
        "n_highrisk_arg_subtypes",
        "year_span",
        "recent_growth",
        "genus_shannon",
        "ecosystem_shannon"
    ]

    for c in numeric_fill_zero_cols:
        fam[c] = pd.to_numeric(fam[c], errors="coerce").fillna(0)

    for c in ["n_plasmids", "n_genus", "n_species", "n_ecosystem"]:
        fam[c] = pd.to_numeric(fam[c], errors="coerce").fillna(0).astype(int)

    # Rank-normalized indicators
    fam["Z_ARG"] = rank_normalize(fam["mean_arg_count"])
    fam["Z_mobile_ARG"] = rank_normalize(fam["mean_mobile_arg_count"])
    fam["Z_ARG_subtype"] = rank_normalize(fam["mean_arg_subtype_count"])

    fam["Z_n_genus"] = rank_normalize(fam["n_genus"])
    fam["Z_n_species"] = rank_normalize(fam["n_species"])
    fam["Z_genus_shannon"] = rank_normalize(fam["genus_shannon"])

    fam["Z_n_ecosystem"] = rank_normalize(fam["n_ecosystem"])
    fam["Z_ecosystem_shannon"] = rank_normalize(fam["ecosystem_shannon"])

    fam["Z_highrisk_subtypes"] = rank_normalize(fam["n_highrisk_arg_subtypes"])

    fam["Z_year_span"] = rank_normalize(fam["year_span"])
    fam["Z_recent_growth"] = rank_normalize(fam["recent_growth"])

    # Module scores
    fam["AMR_score"] = (
        0.3 * fam["Z_ARG"] +
        0.3 * fam["Z_mobile_ARG"] +
        0.4 * fam["Z_ARG_subtype"]
    )

    fam["mobility_score"] = (
        1 * fam["transfer_score_mean"] +
        0 * fam["MOB_positive_rate"] +
        0 * fam["T4SS_positive_rate"]
    )

    fam["host_score"] = (
        0.3 * fam["Z_n_genus"] +
        0.3 * fam["Z_n_species"] +
        0.4 * fam["Z_genus_shannon"]
    )

    fam["ecosystem_score"] = (
        0.4 * fam["Z_n_ecosystem"] +
        0.6 * fam["Z_ecosystem_shannon"]
    )

    fam["clinical_score"] = (
        0.5 * fam["human_rate"] +
        0.3 * fam["hospital_rate"] +
        0.2 * fam["wastewater_rate"]
    )

    fam["highrisk_gene_score"] = (
        0.6 * fam["highrisk_arg_positive_rate"] +
        0.4 * fam["Z_highrisk_subtypes"]
    )

    fam["expansion_score"] = (
        0.4 * fam["Z_year_span"] +
        0.6 * fam["Z_recent_growth"]
    )

    fam["prevalence_score"] = rank_normalize(np.log10(fam["n_plasmids"] + 1))

#    fam["prevalence_score"] = winsorized_minmax_log(fam["n_plasmids"], lower_quantile=0.01, upper_quantile=0.99)

    # Raw biological risk score before family-size confidence adjustment
    fam["PRAF_score_raw"] = (
        0.24 * fam["prevalence_score"] +
        0.1 * fam["expansion_score"] +

        0.12 * fam["AMR_score"] +
        0.1 * fam["highrisk_gene_score"] +
        0.1 * fam["clinical_score"] +

        0.12 * fam["host_score"] +
        0.12 * fam["ecosystem_score"] +
        0.1 * fam["mobility_score"] 

    )

    # Evidence confidence weight for small families
    fam["family_size_confidence"] = fam["n_plasmids"].apply(
        lambda n: family_size_confidence_weight(
            n,
            min_family_size=args.min_family_size,
            mode=args.size_weight_mode
        )
    )

    # Final confidence-adjusted PRAF score
    fam["PRAF_score"] = fam["PRAF_score_raw"] * fam["family_size_confidence"]

    # Simple three-level classification
    fam["risk_level"] = pd.cut(
        fam["PRAF_score"],
        bins=[
            -np.inf,
            args.medium_score_cutoff,
            args.high_score_cutoff,
            np.inf
        ],
        labels=[
            "Low",
            "Medium",
            "High"
        ]
    )

    fam = fam.sort_values(
        ["PRAF_score", "PRAF_score_raw", "n_plasmids"],
        ascending=[False, False, False]
    )

    # Output files
    out_all = f"{args.out_prefix}_plasmid_family_risk_scores.tsv"
    out_high = f"{args.out_prefix}_high_risk_plasmid_families.tsv"
    out_plasmid = f"{args.out_prefix}_plasmid_highrisk_ARG_annotation.tsv"
    out_summary = f"{args.out_prefix}_risk_level_summary.tsv"

    fam.to_csv(out_all, sep="\t", index=False)

    fam[
        fam["risk_level"] == "High"
    ].to_csv(out_high, sep="\t", index=False)

    df[
        [
            "plasmid_id",
            "family_id",
            "arg_list",
            "has_highrisk_arg",
            "n_highrisk_arg_subtypes",
            "matched_highrisk_args"
        ]
    ].to_csv(out_plasmid, sep="\t", index=False)

    summary = (
        fam["risk_level"]
        .value_counts()
        .rename_axis("risk_level")
        .reset_index(name="n_families")
    )

    summary["percent"] = summary["n_families"] / summary["n_families"].sum() * 100
    summary.to_csv(out_summary, sep="\t", index=False)

    print(f"[OK] Wrote: {out_all}")
    print(f"[OK] Wrote: {out_high}")
    print(f"[OK] Wrote: {out_plasmid}")
    print(f"[OK] Wrote: {out_summary}")
    print("")
    print("Risk level counts:")
    print(summary.to_string(index=False))


if __name__ == "__main__":
    main()
