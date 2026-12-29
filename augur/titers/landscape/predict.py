"""Predict titers from an existing landscape model.
"""
from augur.argparse_ import ExtendOverwriteDefault
from augur.errors import AugurError
from augur.reconstruct_sequences import load_alignments
from augur.validate import validate_json, ValidateError, load_json_schema
import csv
import json
import numpy as np


def register_parser(parent_subparsers):
    parser = parent_subparsers.add_parser("predict", help=__doc__)

    parser.add_argument("--titers", required=True, help="TSV file with pairs of test_virus and reference_virus to predict log2 titers for with optional serum id and observed log2 titer")
    parser.add_argument("--alignments", nargs="+", action=ExtendOverwriteDefault, required=True, help="sequence to be used in the substitution model, supplied as FASTA files")
    parser.add_argument("--gene-names", nargs="+", action=ExtendOverwriteDefault, required=True, help="names of the sequences in the alignment, same order assumed")
    parser.add_argument("--model", required=True, help="JSON file with model parameters")
    parser.add_argument("--by-serum-group", action="store_true", help="predict titers per serum group from the given model parameters")
    parser.add_argument("--seed", type=int, help="random seed to use for sampling predicted titers from a normal distribution")
    parser.add_argument("--float-precision", type=int, default=3, help="precision of floats in output")
    parser.add_argument("--disable-posterior-predictive-sampling", action="store_true", help="disable posterior predictive sampling when the given model has posterior samples with an uncertainty parameter. Forces predictions to estimate the posterior mean instead of a new sample from the posterior predictive distribution.")
    parser.add_argument("--disable-potency-effects", action="store_true", help="do not add serum potency effects from model to predictions")
    parser.add_argument("--output-format", choices=["csv", "tsv"], default="tsv", help="specify output format")
    parser.add_argument("--quiet", action="store_true", help="don't print debugging information")
    parser.add_argument("--max-posterior-samples", type=int, help="maximum posterior samples to use for predictions")
    parser.add_argument("--included-substitutions", help="text file with a list of substitutions to filter model predictions to")
    parser.add_argument("--output", required=True, help="TSV file with predicted titers for each row of the input titers")

    return parser


def run(args):
    alignments = load_alignments(args.alignments, args.gene_names)
    alignment_by_virus = {}
    for gene, alignment in alignments.items():
        for record in alignment:
            if record.name not in alignment_by_virus:
                alignment_by_virus[record.name] = {}

            alignment_by_virus[record.name][gene] = str(record.seq)

    # Load model.
    with open(args.model, "r", encoding="utf-8") as fh:
        model = json.load(fh)

    schema_validator = load_json_schema("schema-titers-landscape-fit.json")
    try:
        validate_json(model, schema_validator, args.model)
    except ValidateError as e:
        raise AugurError(e)

    sigma = np.array(model["sigma"])
    posterior_samples = len(sigma)
    if args.max_posterior_samples is None:
        max_posterior_samples = posterior_samples
    else:
        max_posterior_samples = args.max_posterior_samples

    included_substitutions = None
    if args.included_substitutions:
        with open(args.included_substitutions, "r", encoding="utf-8") as fh:
            included_substitutions = {
                line.strip()
                for line in fh
            }

        if not args.quiet:
            print(f"Limiting predictions to effects for {len(included_substitutions)} substitutions.")

    serum_group_field = model.get("serum_group")

    total_titers = 0
    distinct_sera = set()
    distinct_viruses = set()
    reported_sera = set()

    new_fieldnames = [
        "posterior_sample_id",
        "modeled_mean_log2_titer",
        "predicted_centered_log2_titer",
        "predicted_log2_titer",
    ]

    with open(args.titers, newline='', encoding="utf-8") as csvfile:
        if args.output_format == "tsv":
            delimiter = "\t"
        else:
            delimiter = ","

        titers = csv.DictReader(
            csvfile,
            delimiter="\t" if args.titers.endswith(".tsv") else ",",
        )

        with open(args.output, "w", newline="", encoding="utf-8") as outfile:
            predicted_titers = csv.DictWriter(
                outfile,
                fieldnames=titers.fieldnames + new_fieldnames,
                delimiter=delimiter,
                lineterminator="\n",
            )
            predicted_titers.writeheader()

            # For each test virus in the input file, find the substitutions that
            # exist in their sequence, sum the effect of those substitutions
            # from the model.
            rng = np.random.default_rng(seed=args.seed)

            for record in titers:
                total_titers += 1
                test_virus = record["virus_strain"]
                distinct_viruses.add(test_virus)

                # Find substitutions.
                substitutions = []
                for gene, sequence in alignment_by_virus[test_virus].items():
                    for i in range(len(sequence)):
                        substitution = f"{gene}:{i + 1}{sequence[i]}"

                        if included_substitutions is None or substitution in included_substitutions:
                            substitutions.append(substitution)

                if "serum_id" in record:
                    serum_id = record["serum_id"]
                    distinct_sera.add(serum_id)
                else:
                    serum_id = None

                serum_group = record.get(serum_group_field)

                # Sum substitution effects. Use group-specific effects when they
                # are requested and the group for the current record has an
                # effect in the model. Otherwise, use the population-average
                # effects.
                if args.by_serum_group and serum_group in model.get("serum_substitution", {}):
                    if not args.quiet:
                        print(f"Using group-level effect for {serum_group}")

                    titer = np.array([
                        np.array(model["serum_substitution"][serum_group][sub])
                        for sub in substitutions
                        if sub in model["serum_substitution"][serum_group]
                    ]).sum(axis=0)
                else:
                    titer = np.zeros(posterior_samples) + np.array([
                        np.array(model["substitution"][sub])
                        for sub in substitutions
                        if sub in model["substitution"]
                    ]).sum(axis=0)

                # Calculate observation error from predicted mean titer.
                if args.disable_posterior_predictive_sampling:
                    sampled_titer = titer
                else:
                    sampled_titer = rng.normal(
                        titer,
                        sigma,
                    )

                sampled_titer = sampled_titer.round(args.float_precision)

                if isinstance(sampled_titer, float) and sampled_titer == 0.0:
                    sampled_titer = np.zeros(posterior_samples)

                for posterior_sample_id in range(posterior_samples - max_posterior_samples, posterior_samples):
                    record["posterior_sample_id"] = posterior_sample_id
                    record["predicted_centered_log2_titer"] = sampled_titer[posterior_sample_id]

                    # Use the modeled mean titer per serum, if one exists.
                    # Otherwise, check for an empirical mean titer in the input
                    # record.
                    if not args.disable_potency_effects and serum_id in model["potency"]:
                        record["modeled_mean_log2_titer"] = model["potency"][serum_id][posterior_sample_id]
                        record["predicted_log2_titer"] = (
                            record["predicted_centered_log2_titer"] + record["modeled_mean_log2_titer"]
                        ).round(args.float_precision)
                    elif "mean_log2_titer" in record:
                        record["predicted_log2_titer"] = (
                            record["predicted_centered_log2_titer"] + float(record["mean_log2_titer"])
                        ).round(args.float_precision)

                    predicted_titers.writerow(record)

    if not args.quiet:
        print(f"Predicted {total_titers} measurements for {len(distinct_sera)} sera and {len(distinct_viruses)} viruses.")
