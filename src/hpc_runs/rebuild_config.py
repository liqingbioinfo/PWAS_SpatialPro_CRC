"""Create a dedicated M2 PWAS run beside the Slurm logs."""
from pathlib import Path
import sys
import yaml


def create(source, target):
    text = source.read_text(encoding="utf-8")
    expected = yaml.safe_load(text)
    model = expected["PWAS"]
    association = model.get("m2_association") or model["association"]
    previous = model["output_dir"]
    new = target.resolve().parent / "pwas_models_covar"
    if association["output_dir"] != previous + "/SPrediXcan_PWAS_association":
        raise ValueError("Unexpected association directory. Check the cohort YAML.")
    model["output_dir"] = str(new)
    association["output_dir"] = str(new / "SPrediXcan_PWAS_association")
    # Preserve R YAML types, comments and anchors. Only the two output paths may change.
    updated = text.replace(previous, str(new))
    if yaml.safe_load(updated) != expected:
        raise ValueError("Rebuild would change other settings")
    new.mkdir(exist_ok=False)
    with target.open("x", encoding="utf-8") as handle:
        handle.write(updated)
    print("Rebuild config:", target.resolve())
    print("Model output:", new)


if __name__ == "__main__":
    create(Path(sys.argv[1]), Path(sys.argv[2]))
