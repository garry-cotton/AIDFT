import os

base_path = "D:/tmp"
experiment = "wiener"
calibration_type = "calibration.1d"
overwrite = False

base_path = f"{base_path}/{experiment}/{calibration_type}"

for env in ["", "/test"]:
    env_path = base_path + env
    xs = []
    ys = []

    for dataset in ["train", "val"]:
        dat_path = env_path + "/" + dataset

        print(f"Processing {dataset} dataset")

        print("Loading x csv files")
        for file in os.listdir(dat_path):
            path = os.path.abspath(dat_path + "/" + file)
            if file.find("sims") > -1 and file.find(".x.") > -1:
                print(file)
                #xs.append(dd.read_csv(path).compute())