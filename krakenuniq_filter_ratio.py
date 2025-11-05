#!/usr/bin/env python3
# -*- coding: utf-8 -*-

from sys import argv
import pandas as pd

krakenuniq_output = argv[1]

n_unique_kmers = int(argv[2])
n_tax_reads = int(argv[3])

# Read and filter KrakenUniq output
kraken_output_df = pd.read_csv(krakenuniq_output, delimiter="\t", comment="#")

# Filter by n_unique_kmers
kraken_output_df["ratio"] = kraken_output_df["kmers"] / kraken_output_df["taxReads"]
kraken_output_df = kraken_output_df[kraken_output_df["rank"] == "species"]
print(f"Data set with only species: {kraken_output_df.shape}")
kraken_output_df = kraken_output_df[kraken_output_df["kmers"] > n_unique_kmers]
print(f"Data set dimensions after breadth of coverage filter: {kraken_output_df.shape}")

# Filter by n_reads classified as taxa
kraken_output_df = kraken_output_df[kraken_output_df["taxReads"] > n_tax_reads]
kraken_output_df = kraken_output_df.sort_values(by="%", ascending=False)

print(f"Data set dimensions after depth of coverage filter: {kraken_output_df.shape}")

kraken_output_df = kraken_output_df[kraken_output_df["ratio"] > 2]
print(f"Data set dimensions after ratio filter: {kraken_output_df.shape}")


kraken_output_df.to_csv(f"{krakenuniq_output}.filtered", sep="\t", index=False)
