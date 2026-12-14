"""Mixed linear models for genome-wide association mapping (research implementation)."""

__version__ = "2.3.0.dev11"

__all__ = [
    "LMM",
    "LMFit",
    "Genotypes",
    "Phenotypes",
    "GwasResult",
    "gwas",
    "gwas_by_group",
    "hratt_step1",
    "hratt_step2",
    "HrattStep1",
    "Dosages",
    "kinship",
    "lmm",
    "pca",
    "simulate",
    "plot_manhattan",
    "plot_qq",
    "__version__",
]

_LAZY = {
    "LMM": ("mixmogam.lmm", "LMM"),
    "LMFit": ("mixmogam.lmm", "LMFit"),
    "Genotypes": ("mixmogam.genotypes", "Genotypes"),
    "Phenotypes": ("mixmogam.phenotypes", "Phenotypes"),
    "GwasResult": ("mixmogam.results", "GwasResult"),
    "gwas": ("mixmogam.association", "gwas"),
    "gwas_by_group": ("mixmogam.association", "gwas_by_group"),
    "hratt_step1": ("mixmogam.steps", "hratt_step1"),
    "hratt_step2": ("mixmogam.steps", "hratt_step2"),
    "HrattStep1": ("mixmogam.steps", "HrattStep1"),
    "Dosages": ("mixmogam.genotypes", "Dosages"),
    "kinship": ("mixmogam.kinship", None),
    "lmm": ("mixmogam.lmm", None),
    "pca": ("mixmogam.pca", None),
    "simulate": ("mixmogam.simulate", None),
    "plot_manhattan": ("mixmogam.plotting", "plot_manhattan"),
    "plot_qq": ("mixmogam.plotting", "plot_qq"),
}


def __getattr__(name):
    if name in _LAZY:
        import importlib

        module_name, attr = _LAZY[name]
        module = importlib.import_module(module_name)
        return module if attr is None else getattr(module, attr)
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")


def __dir__():
    return sorted(__all__)
