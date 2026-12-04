"""harmonised group mapping shared by x01b and x01c (copied verbatim from x01b)."""
import numpy as np


def harm(ct, sub):
    if ct == "Epithelial cells":
        if sub in ("tS1", "tS2", "tS3") or not isinstance(sub, str): return "tumour_sample_epithelial"   # amendment B5
        return {"Malignant cells": "malignant_epithelial", "AT2": "AT2", "AT1": "AT1"}.get(sub, "other_nonmalignant_epithelial")
    if isinstance(sub, str) and sub.endswith("ECs"): return "endothelial"
    if ct == "Endothelial cells": return "endothelial"
    if ct == "Fibroblasts": return "smooth_muscle_pericyte" if sub in ("Smooth muscle cells", "Pericytes") else ("mesothelial" if sub == "Mesothelial cells" else "fibroblast_stromal")
    return {"T lymphocytes": "T_cells", "B lymphocytes": "B_cells", "NK cells": "NK_cells", "Myeloid cells": "myeloid", "MAST cells": "mast"}.get(ct, "other")


