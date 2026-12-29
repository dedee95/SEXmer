# Third-Party Notices

SEXmer v2.0.0 embeds and builds upon the following third-party bioinformatics component:

## minimap2-pure-rs (Minimap2)
- **Upstream pure-Rust port:** Henriksson Lab (`https://github.com/henriksson-lab/minimap2-pure-rs`), MIT License
- **Original Minimap2 algorithm & C implementation:** Heng Li (`https://github.com/lh3/minimap2`), MIT License
- **Citation:** Li, H. (2018). Minimap2: pairwise alignment for nucleotide sequences. *Bioinformatics*, 34(18), 3094–3100.

## Algorithmic Attribution
- **KMC3:** Signature-based disk-partitioned super-k-mer counting architecture in `SEXmer count` is inspired by KMC3 (Kokot, M., Dlugosz, M., & Deorowicz, S., 2017, *Bioinformatics*, 33(17), 2759–2761).
- **Population Sex-Specific K-mer Discovery:** Biological framework in `SEXmer scan` is inspired by Akagi, T. et al. (2014, *Science*, 346(6209), 646–650).
