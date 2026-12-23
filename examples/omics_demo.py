"""Write a small deterministic, synthetic molecular dataset. No network access."""

from pathlib import Path
import argparse
import numpy as np
import pandas as pd


def prepare(out, genome=False):
    out.mkdir(parents=True, exist_ok=True)
    if any(out.iterdir()):
        raise ValueError("Use an empty example directory")
    rng = np.random.default_rng(62)
    genes = [f"Gene{i:02}" for i in range(32)]
    data = []
    for layer in ["RNA", "ATAC"]:
        for i, gene in enumerate(genes):
            for donor in range(10):
                before = rng.normal(6, 1)
                delta = (1 if i < 6 else -1 if i >= 26 else 0) + rng.normal(0, 0.5)
                data.append((gene, layer, donor, before, before + delta))
    pd.DataFrame(data, columns="gene layer donor before after".split()).to_csv(
        out / "pairs.csv", index=False
    )
    pd.DataFrame(
        {"gene": genes, "module": ["Set A"] * 8 + ["Set B"] * 16 + ["Set C"] * 8}
    ).to_csv(out / "sets.csv", index=False)
    if genome:
        import pyBigWig
        import hictkpy

        chrom = "chrDemo"
        sites = np.arange(4000, 36000, 1000)
        pd.DataFrame(
            dict(gene=genes, chrom=chrom, tss=sites, strand=["+", "-"] * 16)
        ).to_csv(out / "sites.csv", index=False)
        for name, width in [("ATAC", 110), ("ChIP", 260)]:
            with pyBigWig.open(str(out / (name + ".bw")), "w") as bw:
                bw.addHeader([(chrom, 40000)])
                x = np.arange(40000)
                y = rng.random(len(x))
                for t in sites:
                    y += rng.uniform(2, 8) * np.exp(-0.5 * ((x - t) / width) ** 2)
                bw.addEntries(chrom, 0, values=y.tolist(), span=1, step=1)
        writer = hictkpy.hic.FileWriter(
            out / "demo.hic",
            {chrom: 40000},
            1000,
            assembly="mock",
            skip_all_vs_all_matrix=True,
        )
        i, j = np.triu_indices(40)
        writer.add_pixels(
            pd.DataFrame(
                dict(
                    bin1_id=i,
                    bin2_id=j,
                    count=rng.poisson(60 / (1 + j - i)).astype("int32") + 1,
                )
            )
        )
        writer.finalize().close()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--genome", action="store_true")
    args = parser.parse_args()
    prepare(args.out, args.genome)
