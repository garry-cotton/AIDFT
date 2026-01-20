import os
import torch
from itertools import product

def convert_models_to_cpu():

    experiments = ["wiener", "ou"]
    calibrations = ["calibration.1d", "calibration.2d"]
    nn_types = ["ffnn", "cnn"]
    variant = ["small", "large"]
    grid = product(experiments, calibrations, nn_types, variant)

    for combo in grid:
        experiment, calibration, nn_type, variant = combo
        path = f"{experiment}.{calibration}.summarizer.best.t-False.s-{variant}.{nn_type}"

        if not os.path.exists(path):
            continue

        checkpoint = torch.load(path, map_location=torch.device("cpu"))
        model_state = checkpoint["model_state"]
        torch.save(model_state, f"{path}.cpu.model", _use_new_zipfile_serialization=True)
        print(f"Converted model: {combo}. Saved at {path}.cpu.model")

convert_models_to_cpu()
