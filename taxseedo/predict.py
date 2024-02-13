"""Module for ML prediction"""

import os
from pickle import load
import pandas as pd
from taxseedo.tools import check_outfpath

# from sklearn.svm import SVC
# from sklearn.preprocessing import StandardScaler


class Predict:
    """Class for ML prediction"""
    def __init__(self, output_filepath, cpus=1):
        self.cpus = max(cpus, 1)
        self.taxseedo_data = os.path.join(os.environ["TAXSEEDODB_DATA_PATH"], "data")
        self.model = os.path.join(self.taxseedo_data, "db/model/model.pkl")
        self.scaler = os.path.join(self.taxseedo_data, "db/model/scaler.pkl")
        self.output_filepath = check_outfpath(output_filepath)

    def load(self):
        """Load model"""
        clf = load(open(self.model, "rb"))  # load the model
        sc_fit = load(open(self.scaler, "rb"))  # load the scaler
        return clf, sc_fit

    def read(self):
        """Read csv"""
        hits = pd.read_csv(f"{self.output_filepath}.csv", nrows=1)
        cols = ["Count", "Normalised count", "Proportion of unique seeds (%)"]
        hits = hits[cols]
        return hits

    def run(self):
        """Run prediction"""
        clf, sc_fit = self.load()
        hits = self.read()
        hits_scaled = sc_fit.transform(hits)
        results = clf.predict_proba(hits_scaled)
        prob_dict = dict(zip(clf.classes_, results[0]))
        return prob_dict
