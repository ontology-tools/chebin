import copy


def bonferroni_correction(enrichment_results):
    """Performs Bonferroni correction on the p-values in the enrichment_results dictionary to adjust for multiple hypothesis testing."""

    adjusted_results = copy.deepcopy(enrichment_results)

    # Extract raw p-values
    class_p_list = [(cls, res["p_value"]) for cls, res in enrichment_results.items()]

    m = len(class_p_list)  # number of tests
    correction_map = {}

    for cls, raw_p in class_p_list:
        if raw_p is None:
            corrected_p = None
        else:
            corrected_p = min(raw_p * m, 1.0)  # Bonferroni correction

        adjusted_results[cls]["p_value_corrected"] = corrected_p
        correction_map[cls] = corrected_p

    return adjusted_results, correction_map


def benjamini_hochberg_fdr_correction(enrichment_results):
    """Performs Benjamini-Hochberg FDR (false discovery rate) correction on the p-values in the enrichment_results dictionary to adjust for multiple hypothesis testing."""
    # Extract p-values into a sorted list, filtering out None values
    p_values_with_class = [
        (cls, info["p_value"])
        for cls, info in enrichment_results.items()
        if info["p_value"] is not None
    ]
    p_values_with_class.sort(key=lambda x: x[1])  # Sort by p-value ascending

    m = len(p_values_with_class)  # number of non-None tests
    if m == 0:
        # No valid p-values to correct
        for cls in enrichment_results:
            enrichment_results[cls]["p_value_corrected"] = None
        return enrichment_results

    adj = [None] * m  # list for adjusted p-values

    # Apply Benjamini-Hochberg procedure
    running_min = 1.0  # p-value cannot be higher than 1
    for i in range(m, 0, -1):
        raw_p = p_values_with_class[i - 1][1]
        bh_value = (raw_p * m) / i
        running_min = min(running_min, bh_value)
        adj[i - 1] = running_min

    # Map adjusted p-values back into the results dictionary
    for (cls, _), corrected_p in zip(p_values_with_class, adj):
        enrichment_results[cls]["p_value_corrected"] = corrected_p

    # Mark classes with None p-values as having None corrected p-values
    for cls, info in enrichment_results.items():
        if info["p_value"] is None:
            info["p_value_corrected"] = None

    return enrichment_results


CORRECTION_METHODS = ("benjamini_hochberg", "bonferroni", "none")
DEFAULT_CORRECTION_METHOD = "benjamini_hochberg"
CORRECTION_METHOD_LABELS = {
    "benjamini_hochberg": "Benjamini-Hochberg",
    "bonferroni": "Bonferroni",
    "none": "None",
}


def correction_method_from_flags(bonferroni_correct, benjamini_hochberg_correct):
    """Translate the older pair of boolean flags into a correction method name.

    Benjamini-Hochberg wins if both flags are set, matching the warning the run
    functions print in that case.
    """
    if benjamini_hochberg_correct:
        return "benjamini_hochberg"
    if bonferroni_correct:
        return "bonferroni"
    return "none"


def apply_correction(enrichment_results, method=DEFAULT_CORRECTION_METHOD):
    """Correct p-values once, separately for each hierarchy, in place.

    Each result carries a ``hierarchy`` ("structure" or "role"; results without
    one count as "structure"). The structure and role classes are two separate
    families of hypotheses, so each family is corrected on its own: a structure
    class's corrected p-value does not depend on whether roles were analysed.

    Every class with a p-value gets ``n_tests`` (the size of its family) and
    ``correction_method``. With "none", ``p_value_corrected`` is not set, so
    pruning and display fall back to the raw p-value as before.

    This must be called once, on every tested class, before any pruning: the
    corrected values are then fixed and pruning only decides what is shown.

    Returns:
        tuple: (enrichment_results, summary) where summary is
            {"method": method, "n_tests": {hierarchy: number of tests}}.
    """
    if method not in CORRECTION_METHODS:
        raise ValueError(
            f"Unknown correction method {method!r}; expected one of {CORRECTION_METHODS}.",
        )

    families = {}
    for cls, info in enrichment_results.items():
        families.setdefault(info.get("hierarchy", "structure"), {})[cls] = info

    n_tests_by_family = {}
    for family, members in families.items():
        tested = {
            cls: info for cls, info in members.items() if info["p_value"] is not None
        }
        n_tests = len(tested)
        n_tests_by_family[family] = n_tests

        if method == "benjamini_hochberg":
            # Updates the shared result dicts in place.
            benjamini_hochberg_fdr_correction(members)
        elif method == "bonferroni":
            for info in members.values():
                raw_p = info["p_value"]
                info["p_value_corrected"] = (
                    None if raw_p is None else min(raw_p * n_tests, 1.0)
                )

        for info in tested.values():
            info["n_tests"] = n_tests
            info["correction_method"] = method

    summary = {"method": method, "n_tests": n_tests_by_family}
    return enrichment_results, summary
