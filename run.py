#!/usr/bin/env python3
import argparse
from solver import load_config, solve, write_csv

def main() -> None:
    parser = argparse.ArgumentParser(description="Run 1‑D heat equation solver.")
    parser.add_argument("config", help="Path to YAML configuration file")
    args = parser.parse_args()

    cfg = load_config(args.config)
    x, u_saved = solve(cfg)
    write_csv(x, u_saved, cfg["output_file"])
    print(f"Finished. Output → {cfg['output_file']}")

if __name__ == "__main__":
    main()