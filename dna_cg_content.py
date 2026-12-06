"""
Project L1 - DNA nucleotide composition and CG content

1. Generates a random DNA sequence of 200 bases (same idea as the
   FaBox random sequence generator: A, T, G, C with equal probability).
2. Computes the percentage of A, T, G, C and of "CG" dinucleotides.
3. Draws a column (bar) plot of the CG content along the sequence
   (sliding window), Y axis = % CG.

Usage:
    python dna_cg_content.py                 # random 200b sequence
    python dna_cg_content.py --seed 7        # reproducible sequence
    python dna_cg_content.py --seq ACGT...   # analyse your own sequence
    python dna_cg_content.py --window 20     # window size for the plot
"""
import argparse
import random

import matplotlib.pyplot as plt


def generate_dna(length=200, seed=None):
    rng = random.Random(seed)
    return "".join(rng.choice("ATGC") for _ in range(length))


def nucleotide_percentages(seq):
    n = len(seq)
    return {b: seq.count(b) * 100.0 / n for b in "ATGC"}


def cg_dinucleotide_percentage(seq):
    """% of 'CG' among all overlapping dinucleotides (n-1 positions)."""
    pairs = len(seq) - 1
    count = sum(1 for i in range(pairs) if seq[i:i + 2] == "CG")
    return count, count * 100.0 / pairs


def gc_content(seq):
    return (seq.count("G") + seq.count("C")) * 100.0 / len(seq)


def windowed_cg(seq, window=20):
    """Non-overlapping windows: % of C+G bases in each window."""
    starts = list(range(0, len(seq), window))
    values = [gc_content(seq[s:s + window]) for s in starts]
    labels = [f"{s + 1}-{min(s + window, len(seq))}" for s in starts]
    return labels, values


def wrap(seq, width=50):
    return "\n".join(seq[i:i + width] for i in range(0, len(seq), width))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--length", type=int, default=200)
    ap.add_argument("--seed", type=int, default=None)
    ap.add_argument("--seq", type=str, default=None)
    ap.add_argument("--window", type=int, default=20)
    ap.add_argument("--out", type=str, default="cg_content_plot.png")
    args = ap.parse_args()

    seq = (args.seq.upper() if args.seq else generate_dna(args.length, args.seed))
    perc = nucleotide_percentages(seq)
    cg_count, cg_perc = cg_dinucleotide_percentage(seq)
    gc = gc_content(seq)
    labels, values = windowed_cg(seq, args.window)

    # ---- console output ----
    print("=" * 56)
    print(f" DNA sequence ({len(seq)} b)")
    print("=" * 56)
    print(wrap(seq))
    print("-" * 56)
    for b in "ATGC":
        print(f" {b}: {seq.count(b):4d}  ->  {perc[b]:6.2f} %")
    print("-" * 56)
    print(f" CG dinucleotides: {cg_count} of {len(seq) - 1} pairs -> {cg_perc:.2f} %")
    print(f" Total C+G content (GC%): {gc:.2f} %")
    print("-" * 56)
    print(f" CG content per window of {args.window} b:")
    for lab, v in zip(labels, values):
        print(f"   {lab:>9}: {v:6.2f} %")
    print("=" * 56)

    # ---- graphical output ----
    fig = plt.figure(figsize=(12, 8))
    fig.suptitle("Project L1 - DNA nucleotide composition & CG content",
                 fontsize=14, fontweight="bold")
    gs = fig.add_gridspec(2, 2, height_ratios=[1, 1.3])

    ax_seq = fig.add_subplot(gs[0, 0])
    ax_seq.axis("off")
    ax_seq.set_title(f"Sequence ({len(seq)} b)", loc="left")
    ax_seq.text(0, 1, wrap(seq), family="monospace", fontsize=9, va="top")

    ax_nuc = fig.add_subplot(gs[0, 1])
    bars = ax_nuc.bar(list("ATGC") + ["CG"],
                      [perc[b] for b in "ATGC"] + [cg_perc],
                      color=["#4C72B0", "#55A868", "#C44E52", "#8172B2", "#CCB974"])
    ax_nuc.bar_label(bars, fmt="%.2f%%")
    ax_nuc.set_ylabel("%")
    ax_nuc.set_title("Nucleotide % and CG dinucleotide %")
    ax_nuc.set_ylim(0, max(max(perc.values()), cg_perc) * 1.25)

    ax_cg = fig.add_subplot(gs[1, :])
    bars = ax_cg.bar(labels, values, color="#2A9D8F")
    ax_cg.bar_label(bars, fmt="%.0f")
    ax_cg.axhline(gc, color="red", ls="--", label=f"overall C+G = {gc:.2f}%")
    ax_cg.set_ylim(0, 100)
    ax_cg.set_xlabel(f"Sequence position (window = {args.window} b)")
    ax_cg.set_ylabel("CG content (%)")
    ax_cg.set_title("CG content along the sequence")
    ax_cg.legend()
    plt.setp(ax_cg.get_xticklabels(), rotation=30)

    fig.tight_layout()
    fig.savefig(args.out, dpi=120)
    print(f"Plot saved to {args.out}")
    plt.show()


if __name__ == "__main__":
    main()
