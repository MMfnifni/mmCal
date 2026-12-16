import random
from pathlib import Path

def write_fft_random_matrix(filename, rows, cols, seed=1234):
    random.seed(seed)

    with open(filename, "w", encoding="utf-8") as f:
        f.write("{")

        for i in range(rows):
            f.write("{")
            for j in range(cols):
                val = random.uniform(-1.0, 1.0)
                f.write(f"{val:.10f}")
                if j != cols - 1:
                    f.write(",")
            f.write("}")
            if i != rows - 1:
                f.write(",")

        f.write("}")

    print(f"Written: {filename}")


if __name__ == "__main__":
    directory = Path(__file__).resolve().parents[2] / "test_results" / "fft"
    directory.mkdir(parents=True, exist_ok=True)
    write_fft_random_matrix(directory / "fft_random_1536.txt", 1536, 1536)
