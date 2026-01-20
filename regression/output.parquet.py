import pandas as pd
import argparse
import dask.dataframe as dd
import os
import pyarrow as pa
import pyarrow.parquet as pq
from tqdm import tqdm

base_path = "D:/tmp"
experiment = "wiener"
calibration_type = "calibration.1d"
overwrite = False

if "__file__" in locals():
    base_path = "../simulations"
    parser = argparse.ArgumentParser()
    parser.add_argument("-e", "--experiment", required=True, choices=["wiener", "ou"], type=str,
                        help="Select the experiment: wiener, ou")
    parser.add_argument("-t", "--calibration_type", required=True, choices=["calibration.1d", "calibration.2d"],
                        type=str, help="Select the calibration type: calibration.1d, calibration.2d")
    parser.add_argument("-o", "--overwrite", action="store_true", default=False,
                        help="Boolean flag. Existing files will be overwritten.")

    args = parser.parse_args()
    experiment = args.experiment
    calibration_type = args.calibration_type
    overwrite = args.overwrite

base_path = f"{base_path}/{experiment}/{calibration_type}"

for env in ["", "/test"]:
    env_path = base_path + env
    xs = []
    ys = []

    for dataset in ["train", "val"]:
        dat_path = env_path + "/" + dataset

        print(f"Processing {dataset} dataset")

        print("Loading x csv files")
        x_files = []
        for file in os.listdir(dat_path):
            path = os.path.abspath(dat_path + "/" + file)
            if file.find("sims") > -1 and file.find(".x.") > -1:
                x_files.append(path)

        for file in tqdm(x_files):
            xs.append(dd.read_csv(file).compute())

        print("Loading y csv files")
        y_files = []
        for file in tqdm(os.listdir(dat_path), total=11):
            path = os.path.abspath(dat_path + "/" + file)
            if file.find("sims") > -1 and file.find(".y.") > -1:
                y_files.append(path)

        for file in tqdm(y_files):
            ys.append(dd.read_csv(file).compute())

    if len(xs) == 0:
        continue

    x = pd.concat(xs, ignore_index=True)
    y = pd.concat(ys, ignore_index=True)
    multi = 2 if calibration_type == "calibration.2d" else 1
    idxs = [1000000 * i * multi for i in range(10)]
    idxs.extend([100000 * i * multi for i in range(10)])
    idxs.append(11000000 * multi)
    n = len(idxs) - 1

    print("Saving parquets")
    for i in tqdm(range(n)):
        start = i
        end = i + 1
        dataset = "val" if i > 9 else "train"
        k = i % 10
        #x_chunk = dd.from_pandas(x.iloc[start:end, ])
        x_chunk = x.iloc[start:end, ]
        x_path = f"{env_path}/{dataset}/sims.x.{k + 1}.parquet"
        table = pa.Table.from_pandas(x_chunk)
        pq.write_table(table, x_path)
        #dd.to_parquet(x_chunk, x_path, overwrite=overwrite)
        del x_chunk
        del table

        #y_chunk = dd.from_pandas(y.iloc[start:end, ])
        y_chunk = y.iloc[start:end,]
        y_path = f"{env_path}/{dataset}/sims.y.{k + 1}.parquet"
        table = pa.Table.from_pandas(y_chunk)
        pq.write_table(table, y_path)
        #dd.to_parquet(y_chunk, y_path, overwrite=overwrite)
        del y_chunk
        del table

