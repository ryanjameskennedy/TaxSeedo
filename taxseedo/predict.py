"""Estimate how likely the top hit is correct using the optional SVM model.

The model and its scaler are scikit-learn pickles distributed with the
database (``db/model/model.pkl`` and ``db/model/scaler.pkl``). Unpickling runs
code from the file, so only load models from a database you trust.
"""

from __future__ import annotations

import pickle
from pathlib import Path

from taxseedo.classify import Hit

FEATURES = ["Count", "Normalised count", "Proportion of unique seeds (%)"]


class ModelError(RuntimeError):
    """Raised when the confidence model is missing or cannot be used."""


class ConfidenceModel:
    """Predicts P(top hit is a true positive) from its seed statistics."""

    def __init__(self, model_dir: str | Path):
        model_dir = Path(model_dir)
        paths = [model_dir / "model.pkl", model_dir / "scaler.pkl"]
        missing = [str(path) for path in paths if not path.is_file()]
        if missing:
            raise ModelError("Confidence model not found: " + ", ".join(missing))
        try:
            import pandas  # pylint: disable=import-outside-toplevel,unused-import
            import sklearn  # pylint: disable=import-outside-toplevel,unused-import
        except ImportError as error:
            raise ModelError(
                "--predict needs scikit-learn: pip install 'taxseedo[predict]'"
            ) from error
        with open(paths[0], "rb") as handle:
            self.classifier = pickle.load(handle)
        with open(paths[1], "rb") as handle:
            self.scaler = pickle.load(handle)

    def probability(self, hit: Hit) -> float:
        """Probability that ``hit`` is the correct classification."""
        import pandas as pd  # pylint: disable=import-outside-toplevel

        features = pd.DataFrame(
            [[hit.count, hit.normalised_count, hit.unique_seed_percent]], columns=FEATURES
        )
        probabilities = self.classifier.predict_proba(self.scaler.transform(features))[0]
        return float(dict(zip(self.classifier.classes_, probabilities))[1])
