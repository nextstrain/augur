"""Fit a landscape model to titers.
"""
from augur.argparse_ import ExtendOverwriteDefault
from augur.errors import AugurError
from augur.reconstruct_sequences import load_alignments
from augur.validate import validate_json, ValidateError, load_json_schema
from collections import Counter
import json
import networkx as nx
import numpy as np
import pandas as pd
from scipy.stats import entropy
import sys
from ruamel.yaml import YAML, YAMLError


JSON_FLOAT_PRECISION = 3

def serialize_array(array):
    return [
        round(item, JSON_FLOAT_PRECISION)
        for item in array.tolist()
    ]


def register_parser(parent_subparsers):
    parser = parent_subparsers.add_parser("fit", help=__doc__)

    parser.add_argument("--titers", required=True, help="file with titer measurements")
    parser.add_argument("--alignments", nargs="+", action=ExtendOverwriteDefault, required=True, help="sequence to be used in the substitution model, supplied as FASTA files")
    parser.add_argument("--gene-names", nargs="+", action=ExtendOverwriteDefault, required=True, help="names of the sequences in the alignment, same order assumed")
    parser.add_argument("--seed", type=int, help="random seed to initialize random number generator")
    parser.add_argument("--reference-alignments", required=True, nargs="+", action=ExtendOverwriteDefault, help="reference amino acid sequence(s) for each gene relative to which substitutions will be considered derived")

    parser.add_argument("--only-parse-alignment", action="store_true", help="parse the alignment to find substitutions and exit without fitting the model")

    parser.add_argument("--group-effects-by", default="serum_id", help="group substitution effects by values in this column of the input titers table. This argument only applies to hierarchical models and is ignored for the non-hierarchical model.")
    parser.add_argument("--min-substitution-count", type=int, help="minimum number of viruses a substitution must be observed in to be included in the model")
    parser.add_argument("--min-substitution-proportion", type=float, help="minimum proportion of viruses that a substitution must be observed in to be included in the model")
    parser.add_argument("--colinearity-threshold", type=float, default=1.0, help="minimum proportion of virus sequences that any pair of substitutions must appear in before they are collapsed into a single colinear cluster of substitutions. Smaller values will create bigger clusters.")
    parser.add_argument("--allowed-substitution-sites", help="distance map JSON representing a subset of sites by gene that should be considered for model fitting. For example, surface exposed residues or known epitope sites.")

    parser.add_argument("--model-config", required=True, help="YAML file with parameters to control model fitting with numpyro")

    parser.add_argument("--output-model", help="JSON file of model parameters")
    parser.add_argument("--output-serum-potencies", help="parquet file of serum-specific potencies (mean titers) per posterior sample.")
    parser.add_argument("--output-substitutions", help="parquet file of substitution weights per posterior sample")
    parser.add_argument("--output-serum-substitutions", help="parquet file of serum-specific substitution weights per posterior sample. Only valid when using the hierarchical titer model.")

    return parser


def base_substitution_model(substitutions=None, sera=None, serum_groups=None, titers=None):
    import jax.numpy as jnp
    import numpyro
    import numpyro.distributions as dist

    P = 0
    S = 0

    if titers is not None:
        mean_serum_titer = jnp.mean(titers)
    else:
        mean_serum_titer = 10.0

    # Set standard deviation of population-average serum titer such that the
    # span of values sampled from a normal distribution with a mean of 7.35 log2
    # units covers possible observed values.
    bP_base = numpyro.sample("bP_base", dist.Normal(mean_serum_titer, 2.5))

    # Set standard deviation of serum-specific average titer to the mean
    # observed value from a distribution of all human sera tested against H3N2
    # viruses from Kikawa et al. 2026a.
    bP_sigma = numpyro.sample("bP_sigma", dist.HalfNormal(0.5))

    with numpyro.plate("sera_plate", sera.shape[1]):
        bP = numpyro.sample("bP", dist.Normal(bP_base, bP_sigma))

    P = jnp.dot(sera, bP)

    with numpyro.plate("substitutions_plate", substitutions.shape[1]):
        # Allow an individual substitution effect to alter the mean serum titer
        # by approximately plus/minus 1 log2 units.
        bS = numpyro.sample("bS", dist.Normal(0.0, 0.5))

    S = jnp.dot(substitutions, bS)

    mu = numpyro.deterministic("mu", P + S)

    # Define a standard deviation for all titer measurements that allows
    # measurement error to span 1 log2 units.
    sigma = numpyro.sample("sigma", dist.HalfNormal(0.5))

    numpyro.sample(
        "obs", dist.Normal(mu, sigma), obs=titers,
    )


def substitution_model(substitutions=None, sera=None, serum_groups=None, titers=None, egg_passaged=None):
    import jax.numpy as jnp
    import numpyro
    import numpyro.distributions as dist

    serum_ids = jnp.argmax(sera, axis=1)
    serum_group_ids = jnp.argmax(serum_groups, axis=1)

    E = 0
    P = 0
    S = 0

    if titers is not None:
        mean_serum_titer = jnp.mean(titers)
    else:
        mean_serum_titer = 10.0

    if egg_passaged is not None:
        # egg_passaged should be boolean integer vector with one entry per titer
        # measurement and a value of 1 when the titer corresponds to an
        # egg-passaged virus and a 0 otherwise. We expect egg-passaging to
        # increase titers relative to cell-passaged viruses, so the effect on
        # predicted titers is forced to be non-negative.
        bE_base = numpyro.sample("bE_base", dist.HalfNormal(0.5))
        E = egg_passaged * bE_base

    # Set mean baseline titer to the mean observed value the given titers with a
    # standard deviation that covers possible observed values.
    bP_base = numpyro.sample("bP_base", dist.Normal(mean_serum_titer, 2.5))

    bP_sigma = numpyro.sample("bP_sigma", dist.HalfNormal(0.5))

    with numpyro.plate("sera_plate", sera.shape[1]):
        bP = numpyro.sample("bP", dist.Normal(bP_base, bP_sigma))

    P = jnp.dot(sera, bP)

    # Define a single standard deviation term for all substitution effects,
    # assuming that different substitutions generally have similar ranges of
    # effects across people. Use a half normal that limits extreme variance in
    # substitution effects across the entire population.
    bS_sigma = numpyro.sample("bS_sigma", dist.HalfNormal(0.5))

    with numpyro.plate("substitutions_plate", substitutions.shape[1]):
        # Allow the average substitution effect to alter the mean serum titer by
        # approximately plus/minus 0.5 log2 units.
        bS_base = numpyro.sample("bS_base", dist.Normal(0.0, 0.25))

        with numpyro.plate("substitutions_serum_groups_plate", serum_groups.shape[1]):
            # Allow an individual person's substitution effect to alter the
            # population-average effect by approximately plus/minus 1 log2
            # units.
            bS_serum = numpyro.sample("bS_serum", dist.Normal(0.0, 0.5))
            bS = numpyro.deterministic("bS", bS_base + bS_serum * bS_sigma)

        bS_selected = bS[serum_group_ids]
        S = jnp.sum(substitutions * bS_selected, axis=1)

    mu = numpyro.deterministic("mu", E + P + S)

    # Define a standard deviation for all titer measurements that allows
    # measurement error to span 1 log2 units.
    sigma = numpyro.sample("sigma", dist.HalfNormal(0.5))

    numpyro.sample(
        "obs", dist.Normal(mu, sigma), obs=titers,
    )


def summarize_convergence(samples):
    from numpyro.diagnostics import summary

    summary_dict = summary(samples, group_by_chain=False)
    return pd.DataFrame([
        {
            "parameter": k,
            "mean_ess": v["n_eff"].mean(),
            "max_r_hat": v["r_hat"].max(),
        }
        for k, v in summary_dict.items()
    ])


def get_divergences(fit_model):
    import jax.numpy as jnp

    return int(jnp.sum(fit_model.get_extra_fields()["diverging"]))


def get_posterior_mu(samples, substitutions=None, sera=None, serum_groups=None, **kwargs):
    import jax.numpy as jnp

    n_samples = samples["sigma"].shape[0]
    n_measurements = substitutions.shape[0]
    posterior_mu = 0.0

    # Handle bS (hierarchical or not)
    if "bS" in samples and substitutions is not None:
        bS = samples["bS"]

        if bS.ndim == 2:
            # Non-hierarchical: bS shape (n_samples, n_subs)
            # substitutions: (n_measurements, n_subs)
            substitution_effect = jnp.dot(bS, substitutions.T)  # shape (n_samples, n_measurements)
        elif bS.ndim == 3:
            # Hierarchical: bS shape (n_samples, n_serum_ids, n_subs)
            serum_index = jnp.argmax(serum_groups, axis=1) # (n_measurements,)
            bS_selected = bS[:, serum_index, :]  # shape: (n_samples, n_measurements, n_subs)

            # substitutions: (n_measurements, n_subs)
            # Need to broadcast and multiply: (n_samples, n_measurements, n_subs)
            substitutions_exp = jnp.expand_dims(substitutions, 0)  # shape: (1, n_measurements, n_subs)
            sub_prod = bS_selected * substitutions_exp  # shape: (n_samples, n_measurements, n_subs)
            substitution_effect = jnp.sum(sub_prod, axis=-1)  # shape: (n_samples, n_measurements)
        else:
            raise ValueError("Unsupported shape for bS.")

        posterior_mu += substitution_effect

    # Handle bP
    if "bP" in samples and sera is not None:
        # bP: (n_samples, n_sera)
        # sera: (n_measurements, n_sera)
        serum_effect = jnp.dot(samples["bP"], sera.T)  # shape: (n_samples, n_measurements)
        posterior_mu += serum_effect

    return posterior_mu.T  # shape: (n_measurements, n_samples)


def convert_censored_titer_to_floats(titer):
    if titer.startswith("<"):
        val = float(titer[1:]) / 2
    elif titer.startswith(">"):
        val = float(titer[1:]) * 2
    else:
        val = float(titer)

    return val


def build_substitutions_indicator_by_virus(alignments, substitutions):
    alignment_index_by_strain_name = {
        record.id: index
        for index, record in enumerate(list(alignments.values())[0])
    }

    sub_indicator_by_virus = {}
    for virus, virus_index in alignment_index_by_strain_name.items():
        indicator = np.zeros(shape=len(substitutions), dtype=int)

        for substitution_index, substitution in enumerate(substitutions):
            gene, position_allele = substitution.split(":")
            position = int(position_allele[:-1])
            allele = position_allele[-1]

            if str(alignments[gene][virus_index].seq)[position - 1] == allele:
                indicator[substitution_index] = 1

        sub_indicator_by_virus[virus] = indicator

    return sub_indicator_by_virus


def determine_relevant_substitutions(
        alignments,
        genes,
        reference_alignments,
        min_substitution_count=0,
        colinearity_threshold=1.0,
        sites_allowed=None,
        ignored_alleles=("X",),
):
    entropies = []

    alignment_index_by_strain_name = {
        record.id: index
        for index, record in enumerate(alignments[genes[0]])
    }

    for gene in genes:
        alignment = alignments[gene]
        reference_sequence = str(reference_alignments[gene][0].seq)

        for i in range(alignment.get_alignment_length()):
            # Skip sites that are not specifically allowed.
            if sites_allowed is not None and (i + 1) not in sites_allowed[gene]:
                continue

            counts = pd.Series(
                Counter(
                    [
                        alignment[strain_index, i]
                        for strain_index in range(len(alignment))
                        if alignment[strain_index, i] not in ignored_alleles
                    ]
                )
            )
            frequencies = (counts / counts.sum())

            for allele, allele_frequency in frequencies.to_dict().items():
                entropies.append({
                    "gene": gene,
                    "site": i + 1,
                    "allele": allele,
                    "reference_allele": reference_sequence[i],
                    "substitution": f"{gene}:{i + 1}{allele}",
                    "entropy": entropy(np.array([allele_frequency, 1 - allele_frequency])),
                })

    entropies = pd.DataFrame(entropies)

    # Select substitutions with minimum entropy associated with requested counts.
    min_entropy = entropy(
        np.array([
            min_substitution_count / len(alignment_index_by_strain_name),
            1 - min_substitution_count / len(alignment_index_by_strain_name)
        ])
    )
    entropies_subset = entropies.query(
        f"(entropy >= {min_entropy}) and (allele != reference_allele)"
    ).copy()

    substitutions_by_entropy = entropies_subset["substitution"].values.tolist()

    # Cluster selected substitutions to minimize colinearities. First, build an
    # indicator matrix with one row per virus in the alignment and one column
    # per substitution.
    sub_indicator_by_virus = build_substitutions_indicator_by_virus(
        alignments,
        substitutions_by_entropy,
    )
    sub_indicator_matrix_by_virus = np.array([
        value
        for key, value in sub_indicator_by_virus.items()
    ])

    # Next, build a graph where nodes are substitutions with edges between pairs
    # that shared at least the given proportion of sequences.
    G = nx.Graph()

    for i in range(sub_indicator_matrix_by_virus.shape[1]):
        G.add_node(substitutions_by_entropy[i])

        for j in range(i + 1, sub_indicator_matrix_by_virus.shape[1]):
            G.add_node(substitutions_by_entropy[j])

            shared_viruses = (sub_indicator_matrix_by_virus[:, i] & sub_indicator_matrix_by_virus[:, j]).sum()
            total_viruses = (sub_indicator_matrix_by_virus[:, i] | sub_indicator_matrix_by_virus[:, j]).sum()
            proportion_shared = shared_viruses / total_viruses

            if proportion_shared > colinearity_threshold:
                G.add_edge(substitutions_by_entropy[i], substitutions_by_entropy[j])

    # Find clusters.
    clusters = nx.find_cliques(G)

    # Select representative a substitution from each cluster in the graph as the
    # substitution with the highest entropy.
    entropy_by_substitution = dict(entropies_subset.loc[:, ["substitution", "entropy"]].values)
    cluster_by_substitution = {}
    for _cluster in clusters:
        _representative = sorted(_cluster, key=lambda value: (-entropy_by_substitution[value], int(value.split(":")[1][:-1])))[0]
        cluster_by_substitution[_representative] = _cluster
        print(f"Representative of cluster {_cluster} is {_representative} with entropy of {entropy_by_substitution[_representative]:.2f}")

    print(f"Found {len(substitutions_by_entropy)} initial substitutions and kept {len(cluster_by_substitution)} substitutions after clustering")

    # Return selected substitutions to use for model fitting with their mapping
    # to all substitutions in the corresponding cluster.
    return cluster_by_substitution


def run(args):
    """Fit model.
    """
    try:
        from jax import random
        import jax.numpy as jnp
    except ModuleNotFoundError as e:
        raise AugurError("jax is required for fitting landscape models.") from e

    try:
        import numpyro
        from numpyro.diagnostics import hpdi, summary
        import numpyro.distributions as dist
        from numpyro.infer import init_to_value, MCMC, NUTS
    except ModuleNotFoundError as e:
        raise AugurError("numpyro is required for fitting landscape models.") from e

    # Load data.
    alignments = load_alignments(args.alignments, args.gene_names)
    reference_alignments = load_alignments(args.reference_alignments, args.gene_names)

    # Determine relevant substitutions for the model.
    if args.min_substitution_count:
        min_substitution_count = args.min_substitution_count
    elif args.min_substitution_proportion:
        min_substitution_count = int(
            np.ceil(len(alignments) * args.min_substitution_proportion)
        )
    else:
        min_substitution_count = 0

    if args.allowed_substitution_sites:
        with open(args.allowed_substitution_sites, "r", encoding="utf-8") as fh:
            allowed_substitution_sites_map = json.load(fh)

        sites_allowed = {}
        total_sites_allowed = 0
        for gene, gene_sites in allowed_substitution_sites_map["map"].items():
            sites_allowed[gene] = set()

            for gene_site in gene_sites:
                sites_allowed[gene].add(int(gene_site))
                total_sites_allowed += 1

        print(f"Limiting substitutions to those at {total_sites_allowed} sites defined in {args.allowed_substitution_sites}")
    else:
        sites_allowed = None

    print(f"Determining relevant substitutions relative to reference alignments: {args.reference_alignments!r}.")
    print(f"Requiring at least {min_substitution_count} viruses per substitution.")
    print(f"Clustering substitutions with a proportion of {args.colinearity_threshold} shared viral sequences.")
    substitution_clusters_by_representative = determine_relevant_substitutions(
        alignments,
        args.gene_names,
        reference_alignments,
        min_substitution_count=min_substitution_count,
        colinearity_threshold=args.colinearity_threshold,
        sites_allowed=sites_allowed,
    )
    substitution_values = list(substitution_clusters_by_representative.keys())

    if len(substitution_values) == 0:
        print(
            "ERROR: No relevant substitutions could be found for the given data.",
            "You may need to decrease the --min-substitution-count or --min-substitution-proportion arguments to lower values.",
            file=sys.stderr,
        )
        sys.exit(1)

    if args.only_parse_alignment:
        with open("subs.tsv", "w", encoding="utf-8") as oh:
            print("substitution\tcluster_substitutions\ttotal_cluster_substitutions", file=oh)

            for key, value in substitution_clusters_by_representative.items():
                print(f"{key}\t{value}\t{len(value)}", file=oh)

        sys.exit(0)

    titers = pd.read_csv(
        args.titers,
        sep="\t",
    )

    test_viruses = set(titers["virus_strain"].drop_duplicates().values)
    viruses_with_alignment = {virus.name for virus in list(alignments.values())[0]}

    viruses_without_alignment = test_viruses - viruses_with_alignment
    if len(viruses_without_alignment):
        print(
            "ERROR: Not all test viruses in the given titers have an alignment in the given alignments.",
            file=sys.stderr,
        )
        print(viruses_without_alignment, file=sys.stderr)

        sys.exit(1)

    # Handle lower and upper bounds for titers.
    titers["titer"] = titers["titer"].astype(str).apply(
        convert_censored_titer_to_floats
    )
    titers["log2_titer"] = np.log2(titers["titer"])

    # Load model configuration.
    yaml = YAML(typ="safe")
    with open(args.model_config, "r", encoding="utf-8") as fh:
        try:
            model_config = yaml.load(fh)
        except YAMLError as e:
            raise AugurError(f"The configuration file {args.model_config!r} is not valid YAML.\n" + str(e)) from e

    nuts_config = model_config.get("nuts", {})
    if "dense_mass" in nuts_config:
        nuts_config["dense_mass"] = [
            tuple(params)
            for params in nuts_config["dense_mass"]
        ]

    nuts_config["init_strategy"] = init_to_value(
        values={
            "bP_base": titers["log2_titer"].mean(),
        }
    )

    if model_config.get("hierarchical"):
        if args.group_effects_by not in titers.columns:
            print(
                f"ERROR: Could not find the requested grouping column, {args.group_effects_by!r}, in the titers input data.",
                file=sys.stderr,
            )
            sys.exit(1)

        model = substitution_model
    else:
        model = base_substitution_model

    titer_distances = titers["log2_titer"].values

    if "egg_passaged" in titers.columns:
        egg_passaged_vector = titers["egg_passaged"].astype(int).values
    else:
        egg_passaged_vector = None

    # Build serum matrix.
    serum_to_index = {
        serum: index
        for index, serum in enumerate(
            titers["serum_id"].drop_duplicates().sort_values().values
        )
    }
    index_to_serum = {
        index: serum
        for serum, index in serum_to_index.items()
    }
    serum_values = list(serum_to_index.keys())

    serum_matrix = np.zeros(shape=(titers.shape[0], len(serum_to_index)), dtype=int)
    for measurement_index, serum_id in enumerate(titers["serum_id"].values):
        serum_matrix[measurement_index, serum_to_index[serum_id]] = 1

    print(f"Loaded {titers.shape[0]} measurements for {len(serum_values)} sera and {len(test_viruses)} viruses.")

    if model_config.get("hierarchical"):
        # Build serum group matrix for hierarchical models.
        serum_group_to_index = {
            serum_group: index
            for index, serum_group in enumerate(
                titers[args.group_effects_by].drop_duplicates().sort_values().values
            )
        }
        index_to_serum_group = {
            index: serum_group
            for serum_group, index in serum_group_to_index.items()
        }
        serum_group_values = list(serum_group_to_index.keys())

        serum_group_matrix = np.zeros(shape=(titers.shape[0], len(serum_group_to_index)), dtype=int)
        for measurement_index, serum_group_id in enumerate(titers[args.group_effects_by].values):
            serum_group_matrix[measurement_index, serum_group_to_index[serum_group_id]] = 1

        print(f"Grouping substitutions effects for {len(serum_group_values)} groups by {args.group_effects_by!r} column of titers.")
    else:
        serum_group_matrix = None
        serum_group_values = None

    # Build substitution matrix with one row per measurement, one column per
    # substitution, and a 1 indicating the presence of that substitution in the
    # virus represented by that measurement.
    sub_indicator_by_virus = build_substitutions_indicator_by_virus(
        alignments,
        substitution_values,
    )
    substitutions = np.array([
        sub_indicator_by_virus[virus]
        for virus in titers["virus_strain"].values
    ])

    # Setup random number generator.
    rng_key = random.PRNGKey(args.seed)

    # Fit model.
    kernel = NUTS(
        model,
        **nuts_config,
    )
    mcmc = MCMC(
        kernel,
        **model_config.get("mcmc", {}),
    )

    model_kwargs = {
        "sera": serum_matrix,
        "serum_groups": serum_group_matrix,
        "substitutions": substitutions,
        "titers": titer_distances,
        "egg_passaged": egg_passaged_vector,
    }
    rng_key, rng_key_ = random.split(rng_key)
    mcmc.run(
        rng_key_,
        **model_kwargs
    )

    # Check convergence statistics.
    samples = mcmc.get_samples()
    print(summarize_convergence(samples))
    print(f"Divergences: {get_divergences(mcmc)}")

    # Calculate posterior mu.
    posterior_mu = get_posterior_mu(samples, **model_kwargs)

    # Report training prediction error as root mean square error.
    posterior_rmse = jnp.apply_along_axis(
        lambda posterior_titers: jnp.sqrt(
            jnp.mean(
                (titer_distances - posterior_titers)**2
            )
        ),
        0,
        posterior_mu,
    )
    mean_posterior_rmse = jnp.mean(posterior_rmse)
    hpdi_posterior_rmse = hpdi(posterior_rmse, 0.95)
    print(f"Posterior RMSE: {mean_posterior_rmse:.2f} (95% HPDI: {hpdi_posterior_rmse[0]:.2f}-{hpdi_posterior_rmse[1]:.2f})")

    # Save model.
    total_posterior_samples = model_config["mcmc"]["num_samples"]
    posterior_samples_to_save = model_config.get(
        "posterior_samples_to_save",
        total_posterior_samples,
    )

    if args.output_model:
        print("Saving model to JSON", flush=True)
        model_params = {
            "references": {
                gene: str(reference_alignments[gene][0].seq)
                for gene in args.gene_names
            },
            "potency": {},
            "bP_base": serialize_array(np.array(samples["bP_base"][-posterior_samples_to_save:])),
            "bP_sigma": serialize_array(np.array(samples["bP_sigma"][-posterior_samples_to_save:])),
            "sigma": serialize_array(np.array(samples["sigma"][-posterior_samples_to_save:])),
        }

        if "bE_base" in samples:
            model_params["bE_base"] = serialize_array(np.array(samples["bE_base"][-posterior_samples_to_save:]))

        # Store potency values nested by reference virus and then serum id.
        print("Saving potency values to JSON", flush=True)
        for index in range(len(serum_values)):
            serum_id = serum_values[index]

            model_params["potency"][serum_id] = serialize_array(
                np.array(
                    samples["bP"][-posterior_samples_to_save:, index]
                )
            )

        if model_config.get("hierarchical"):
            print("Saving serum-specific substitution values to JSON", flush=True)

            model_params["bS_sigma"] = serialize_array(np.array(samples["bS_sigma"][-posterior_samples_to_save:]))
            model_params["substitution"] = {
                substitution_values[index]: serialize_array(np.array(samples["bS_base"][-posterior_samples_to_save:, index]))
                for index in range(len(substitution_values))
            }
            model_params["serum_group"] = args.group_effects_by
            model_params["serum_substitution"] = {}

            for serum_index, serum_group_id in enumerate(serum_group_values):
                model_params["serum_substitution"][str(serum_group_id)] = {
                    substitution_values[sub_index]: serialize_array(np.array(samples["bS"][-posterior_samples_to_save:, serum_index, sub_index]))
                    for sub_index in range(len(substitution_values))
                }
        else:
            print("Saving substitution values to JSON", flush=True)

            model_params["substitution"] = {
                substitution_values[index]: serialize_array(np.array(samples["bS"][-posterior_samples_to_save:, index]))
                for index in range(len(substitution_values))
            }

        print("Writing model to JSON file", flush=True)
        with open(args.output_model, "w", encoding="utf-8") as oh:
            json.dump(
                model_params,
                oh,
            )

        schema_validator = load_json_schema("schema-titers-landscape-fit.json")
        try:
            validate_json(model_params, schema_validator, args.output_model)
        except ValidateError as e:
            raise AugurError(e)

    # Save serum-specific potencies.
    if args.output_serum_potencies:
        print("Saving serum-specific potencies")
        serum_potencies_records = []
        for serum_index, serum in enumerate(serum_values):
            # Select the last N posterior samples to save.
            for sample in range(total_posterior_samples - posterior_samples_to_save, total_posterior_samples):
                serum_potencies_records.append({
                    "posterior_sample": sample,
                    "serum": serum,
                    "value": float(samples["bP"][sample, serum_index]),
                })

        serum_potencies_records = pd.DataFrame(serum_potencies_records)
        serum_potencies_records.to_parquet(args.output_serum_potencies)

    # Save substitution-specific weights.
    if args.output_substitutions:
        print("Saving substitution weights")
        substitution_param = "bS_base"
        substitution_records = []
        for substitution_index, substitution in enumerate(substitution_values):
            # Select the last N posterior samples to save.
            for sample in range(total_posterior_samples - posterior_samples_to_save, total_posterior_samples):
                substitution_records.append({
                    "posterior_sample": sample,
                    "substitution": substitution,
                    "value": float(samples[substitution_param][sample, substitution_index]),
                })

        substitution_records = pd.DataFrame(substitution_records)
        substitution_records.to_parquet(args.output_substitutions)

    # Save serum-specific substitution weights.
    if args.output_serum_substitutions:
        print("Saving serum-specific substitution weights")
        serum_substitution_records = []
        for serum_index, serum in enumerate(serum_group_values):
            for substitution_index, substitution in enumerate(substitution_values):
                # Select the last N posterior samples to save.
                for sample in range(total_posterior_samples - posterior_samples_to_save, total_posterior_samples):
                    serum_substitution_records.append({
                        "posterior_sample": sample,
                        "substitution": substitution,
                        "serum": serum,
                        "value": float(samples["bS"][sample, serum_index, substitution_index]),
                    })

        serum_substitution_records = pd.DataFrame(serum_substitution_records)
        serum_substitution_records.to_parquet(args.output_serum_substitutions)
