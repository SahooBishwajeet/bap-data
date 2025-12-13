# ============================================================================
# OUTPUT CONFIGURATION
# ============================================================================
GENERATE_STATISTICS = True
GENERATE_INSTANCES = True
VERBOSE = True

# ============================================================================
# DATA CONFIGURATION
# ============================================================================
INPUT_DATA_DIR = "data"
OUTPUT_STATS_FILE = "distributions.json"
OUTPUT_DATA_DIR = "generated_data"

# ============================================================================
# GENERATION CONFIGURATION
# ============================================================================
INSTANCES_TO_GENERATE = {
    "Noon": 50,
    "Uniform": 50,
    "Uniform_Noon": 50,
    "Uniform_Uniform": 50,
    "Unit_Noon": 50,
    "Unit_Uniform": 50,
}

# The sizes you want to generate
VESSEL_COUNTS = [16, 18, 20, 32, 36, 40, 64, 72, 80]
RANDOM_SEED = 42

# ============================================================================
# TIDE CONFIGURATION (Keep as is)
# ============================================================================
TIDE_WINDOW_COUNT = 17
TIDE_SPACING_MEAN = 12
TIDE_SPACING_STD = 1
TIDE_DURATION_MEAN = 6
TIDE_DURATION_STD = 1


# ============================================================================
# MAIN CODE
# ============================================================================

import os
import sys
import json
import warnings
from pathlib import Path
from typing import Dict, List, Tuple, Optional, Any
import numpy as np
from scipy import stats
from collections import defaultdict

warnings.filterwarnings("ignore")


class InstanceType:
    NOON = "Noon"
    UNIFORM = "Uniform"
    UNIFORM_NOON = "Uniform_Noon"
    UNIFORM_UNIFORM = "Uniform_Uniform"
    UNIT_NOON = "Unit_Noon"
    UNIT_UNIFORM = "Unit_Uniform"

    @staticmethod
    def parse_filename(filename: str) -> Optional[str]:
        parts = filename.replace(".csv", "").split("_")
        if "Unit" in parts and "Uniform" in parts: return InstanceType.UNIT_UNIFORM
        elif "Unit" in parts and "Noon" in parts: return InstanceType.UNIT_NOON
        elif "Uniform" in parts and parts.count("Uniform") == 2: return InstanceType.UNIFORM_UNIFORM
        elif "Uniform" in parts and "Noon" in parts: return InstanceType.UNIFORM_NOON
        elif "Uniform" in parts: return InstanceType.UNIFORM
        elif "Noon" in parts: return InstanceType.NOON
        return None


class DataLoader:
    @staticmethod
    def load_csv(filepath: str) -> Dict:
        data = {}
        try:
            with open(filepath, "r") as f:
                for line in f:
                    parts = line.strip().split(",")
                    if len(parts) < 2: continue
                    key = parts[0]
                    str_vals = [x.strip() for x in parts[1:] if x.strip() and x.strip().lower() != "none"]
                    if not str_vals: continue

                    try:
                        vals = [float(x) for x in str_vals]
                    except ValueError: continue

                    if key == "length": data["quay_length"] = vals[0]
                    elif key == "Vessels": data["n_vessels"] = int(vals[0])
                    elif key == "Begin": data["tide_begin"] = vals
                    elif key == "End": data["tide_end"] = vals
                    elif key == "Processing": data["processing"] = vals
                    elif key == "Length": data["vessel_length"] = vals
                    elif key == "Arrival": data["arrival"] = vals
        except Exception: return None

        req = ["quay_length", "n_vessels", "arrival", "processing", "vessel_length"]
        if not all(k in data for k in req): return None
        return data

    @staticmethod
    def load_all_instances(data_dir: str) -> Dict[str, List[Dict]]:
        instances_by_type = defaultdict(list)
        path = Path(data_dir)
        for csv in path.glob("*.csv"):
            itype = InstanceType.parse_filename(csv.name)
            if itype:
                data = DataLoader.load_csv(str(csv))
                if data: instances_by_type[itype].append(data)
        return dict(instances_by_type)


class DistributionFitter:
    """Fits distributions and enables sampling via PPF (Inverse CDF)"""

    @staticmethod
    def fit_variable(values: List[float], name: str) -> Dict:
        values = np.array(values)

        # Check if categorical (discrete with few unique values)
        unique_vals, counts = np.unique(values, return_counts=True)
        if len(unique_vals) <= 10:
            probs = counts / len(values)
            return {
                "type": "categorical",
                "values": unique_vals.tolist(),
                "probabilities": probs.tolist()
            }

        # Continuous fitting
        dists = {
            "norm": stats.norm,
            "lognorm": stats.lognorm,
            "uniform": stats.uniform,
            "gamma": stats.gamma,
            "beta": stats.beta
        }

        best_dist = "uniform"
        best_params = (values.min(), values.max() - values.min())
        best_ks = float("inf")

        for dname, dclass in dists.items():
            try:
                if dname == "beta" and (values.min() < 0 or values.max() > 1): continue

                params = dclass.fit(values)
                ks, _ = stats.kstest(values, lambda x: dclass.cdf(x, *params))

                if ks < best_ks:
                    best_ks = ks
                    best_dist = dname
                    best_params = params
            except: continue

        return {
            "type": best_dist,
            "params": [float(p) for p in best_params],
            "min": float(values.min()),
            "max": float(values.max())
        }

    @staticmethod
    def ppf(dist_info: Dict, q: np.ndarray) -> np.ndarray:
        """Percent Point Function (Inverse CDF) for sampling"""
        if dist_info["type"] == "categorical":
            vals = np.array(dist_info["values"])
            probs = np.array(dist_info["probabilities"])
            cum_probs = np.cumsum(probs)
            indices = np.searchsorted(cum_probs, q)
            return vals[np.clip(indices, 0, len(vals)-1)]

        else:
            dclass = getattr(stats, dist_info["type"])
            return dclass.ppf(q, *dist_info["params"])


class InstanceAnalyzer:
    @staticmethod
    def analyze(instances_by_type: Dict) -> Dict:
        stats_db = {}
        for itype, instances in instances_by_type.items():
            if not instances: continue

            arr = [v for i in instances for v in i["arrival"]]
            proc = [v for i in instances for v in i["processing"]]
            leng = [v for i in instances for v in i["vessel_length"]]

            # 1. Fit Marginals
            arr_dist = DistributionFitter.fit_variable(arr, "arrival")
            proc_dist = DistributionFitter.fit_variable(proc, "processing")
            len_dist = DistributionFitter.fit_variable(leng, "length")

            # 2. Compute Correlation Matrix Safely
            data_matrix = np.array([arr, proc, leng])
            min_len = min(len(arr), len(proc), len(leng))
            data_matrix = data_matrix[:, :min_len]

            std_devs = np.std(data_matrix, axis=1)

            if np.any(std_devs == 0):
                with np.errstate(divide='ignore', invalid='ignore'):
                    corr_matrix = np.corrcoef(data_matrix)
                corr_matrix = np.nan_to_num(corr_matrix, nan=0.0)
                np.fill_diagonal(corr_matrix, 1.0)
            else:
                corr_matrix = np.corrcoef(data_matrix)

            avg_quay = float(np.mean([i["quay_length"] for i in instances]))

            stats_db[itype] = {
                "marginals": {
                    "arrival": arr_dist,
                    "processing": proc_dist,
                    "length": len_dist
                },
                "correlation": corr_matrix.tolist(),
                "meta": {"quay_length": avg_quay}
            }

            if VERBOSE:
                print(f"[{itype}] Quay: {avg_quay:.1f} | Arr: {arr_dist['type']} | Proc: {proc_dist['type']} | Len: {len_dist['type']}")

        return stats_db


class InstanceGenerator:
    def __init__(self, stats_db: Dict):
        self.stats = stats_db

    def generate(self, itype: str, n_vessels: int, seed: int) -> Dict:
        if itype not in self.stats: raise ValueError(f"Unknown type: {itype}")

        s = self.stats[itype]
        rng = np.random.default_rng(seed)

        # 1. Generate Correlated Uniforms (Gaussian Copula)
        mean = np.zeros(3)
        cov = np.array(s["correlation"])

        min_eig = np.min(np.linalg.eigvals(cov))
        if min_eig < 0: cov -= 10*min_eig * np.eye(*cov.shape)

        # Sample Z ~ N(0, Cov)
        Z = rng.multivariate_normal(mean, cov, size=n_vessels)

        # Convert to Uniform U ~ U(0,1) via Normal CDF
        U = stats.norm.cdf(Z)

        # 2. Map Uniforms to Target Marginals via PPF
        arrivals = DistributionFitter.ppf(s["marginals"]["arrival"], U[:, 0])
        processing = DistributionFitter.ppf(s["marginals"]["processing"], U[:, 1])
        lengths = DistributionFitter.ppf(s["marginals"]["length"], U[:, 2])

        # 3. Post-processing
        arrivals = np.maximum(0, arrivals)
        processing = np.maximum(1, processing) # Min 1 hour/unit processing

        quay_len = s["meta"]["quay_length"]
        lengths = np.clip(lengths, 0.01, quay_len)

        # Sort by arrival time (standard BAP convention)
        sorted_indices = np.argsort(arrivals)

        # 4. Generate Tides (Independent)
        t_begins, t_ends = self._gen_tides(rng)

        return {
            "quay_length": quay_len,
            "n_vessels": n_vessels,
            "arrival": arrivals[sorted_indices].tolist(),
            "processing": processing[sorted_indices].tolist(),
            "vessel_length": lengths[sorted_indices].tolist(),
            "tide_begin": t_begins,
            "tide_end": t_ends
        }

    def _gen_tides(self, rng):
        begins, ends = [], []
        curr = 1.0
        for _ in range(TIDE_WINDOW_COUNT):
            begins.append(curr)
            dur = max(1, rng.normal(TIDE_DURATION_MEAN, TIDE_DURATION_STD))
            ends.append(curr + dur)
            curr += dur + max(1, rng.normal(TIDE_SPACING_MEAN, TIDE_SPACING_STD))
        return begins, ends

    def save(self, data: Dict, path: str):
        with open(path, "w") as f:
            f.write(f"length,{data['quay_length']}\n")
            f.write(f"Vessels,{data['n_vessels']}\n")
            f.write("Begin," + ",".join(f"{x:.2f}" for x in data["tide_begin"]) + "\n")
            f.write("End," + ",".join(f"{x:.2f}" for x in data["tide_end"]) + "\n")
            f.write("Processing," + ",".join(f"{x:.2f}" for x in data["processing"]) + "\n")
            f.write("Length," + ",".join(f"{x:.2f}" for x in data["vessel_length"]) + "\n")
            f.write("Arrival," + ",".join(f"{x:.2f}" for x in data["arrival"]) + "\n")


def main():
    Path(OUTPUT_DATA_DIR).mkdir(exist_ok=True)

    # 1. Load & Analyze
    print("Loading and Analyzing Data...")
    instances = DataLoader.load_all_instances(INPUT_DATA_DIR)
    stats_db = InstanceAnalyzer.analyze(instances)

    # Save stats
    with open(OUTPUT_STATS_FILE, "w") as f: json.dump(stats_db, f, indent=2)

    # 2. Generate
    if GENERATE_INSTANCES:
        print(f"\nGenerating Instances into {OUTPUT_DATA_DIR}...")
        gen = InstanceGenerator(stats_db)

        total = 0
        for itype, count in INSTANCES_TO_GENERATE.items():
            if itype not in stats_db:
                print(f"Skipping {itype} (no source data found)")
                continue

            for i in range(count):
                for nv in VESSEL_COUNTS:
                    seed = RANDOM_SEED + total
                    try:
                        inst = gen.generate(itype, nv, seed)
                        fname = f"{nv}_{itype}_gen_{i+1}.csv"
                        gen.save(inst, os.path.join(OUTPUT_DATA_DIR, fname))
                        total += 1
                    except Exception as e:
                        print(f"Error generating {itype}: {e}")

        print(f"Done. Generated {total} files.")

if __name__ == "__main__":
    main()
