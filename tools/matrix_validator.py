import argparse
import datetime
import re
import time

import numpy as np


def load_array(path):
    with open(path, "r", encoding="utf-8-sig") as f:
        text = f.read().strip()

    # 要素数だけから行列の形を推定すると，異なる形の入力が同一と判定される。
    if text.startswith("[") and "{" not in text and "}" not in text:
        text = text.replace("[", "{").replace("]", "}")
    if not (text.startswith("{") and text.endswith("}")):
        raise ValueError(f"{path} must contain one matrix")
    body = text[1:-1].strip()
    if not (body.startswith("{") and body.endswith("}")):
        raise ValueError(f"{path} must contain a nonempty list of rows")
    rows = []
    for index, row in enumerate(re.split(r"\}\s*,\s*\{", body[1:-1]), 1):
        # 複素数の符号の前後だけ空白を取り除く。区切りを欠く数値同士は連結しない。
        row = re.sub(r"\s*([+-])\s*", r"\1", row.replace("I", "j"))
        try:
            values = np.asarray(row.split(","), dtype=np.complex128)
        except ValueError as error:
            raise ValueError(f"{path} has an invalid number in row {index}") from error
        if not np.isfinite(values).all():
            raise ValueError(f"{path} has a nonfinite number in row {index}")
        if rows and values.size != rows[0].size:
            raise ValueError(f"{path} row {index} has width {values.size}, expected {rows[0].size}")
        rows.append(values)
    return np.stack(rows)


@np.errstate(over="raise", invalid="raise", divide="raise")
def compare_arrays(file1, file2, eps=1e-15):
    now = datetime.datetime.now()
    today = now.strftime("'%y/%m/%d/%H:%M:%S")
    print(today + " compare started...")

    start = time.perf_counter()
    a = load_array(file1)
    print(f"Loaded: {file1}")
    b = load_array(file2)
    load_end = time.perf_counter()
    print(f"Loaded: {file2}")
    print(f"Load time: {load_end - start:.6f}[s]")

    if a.shape != b.shape:
        raise ValueError(f"Shape mismatch: {a.shape} vs {b.shape}")

    diff = a - b
    abs_err = np.abs(diff)

    max_err = np.max(abs_err)
    mean_err = np.mean(abs_err)

    denom = np.abs(b) + eps
    rel_err = abs_err / denom

    max_rel_err = np.max(rel_err)
    mean_rel_err = np.mean(rel_err)

    energy_a = np.sum(np.abs(a) ** 2)
    energy_b = np.sum(np.abs(b) ** 2)

    energy_err = np.abs(energy_a - energy_b)
    energy_rel_err = energy_err / max(abs(energy_a), eps)

    print("===================================")
    print("Shape:", a.shape)
    print("-----------------------------------")
    print("Max Absolute Error :", max_err)
    print("Mean Absolute Error:", mean_err)
    print("Max Relative Error :", max_rel_err)
    print("Mean Relative Error:", mean_rel_err)
    print("Energy A:", energy_a)
    print("Energy B:", energy_b)
    print("Energy Conservation Error:", energy_err)
    print("Energy Relative Error    :", energy_rel_err)

    end = time.perf_counter()
    print(f"\nTotal elapsed time: {end - start:.6f} [s]")
    print("===================================")

    return {
        "max_err": float(max_err),
        "mean_err": float(mean_err),
        "max_rel_err": float(max_rel_err),
        "mean_rel_err": float(mean_rel_err),
        "energy_err": float(energy_err),
        "energy_rel_err": float(energy_rel_err),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Compare two numeric matrix files.")
    parser.add_argument("first")
    parser.add_argument("second")
    args = parser.parse_args()
    try:
        compare_arrays(args.first, args.second)
    except (OSError, ValueError, FloatingPointError) as error:
        parser.error(str(error))
