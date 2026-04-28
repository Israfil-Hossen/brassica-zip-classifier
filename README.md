# brassica-zip-classifier

Pan-Brassicaceae ZIP transporter classifier with multi-domain quality control and BST functional inference.

## Overview

This tool identifies and classifies plant ZIP transporter sequences (ZRT/IRT-like Proteins) using:
- Pfam multi-domain quality control to filter misannotated proteins
- BST framework residue analysis at 10 conserved coordination positions
- Functional class assignment (BROAD, Zn-selective, Fe/Mn-selective, divergent variants)

The classifier was developed and validated for pan-Brassicaceae characterization 
across 14 species, integrating the Rogers (2000), Zhang (2017), and Dubeaux (2018) 
frameworks. Reference data include 15 Arabidopsis thaliana ZIPs and the BbZIP 
crystal structure.

## Features

- **Pfam multi-domain QC**: distinguishes genuine ZIP transporters from sequences 
  coincidentally matching the Zip domain
- **BST classifier**: predicts functional categories from 10 coordination residues
  (H96, D100, E103, C109, D136, H197, S198, H224, E228, Y295)
- **Divergent subfamily detection**: identifies AT3G08650-like ancient lineage and 
  Brassica-specific YDAK variant
- **Bundled reference dataset**: 15 AtZIPs + BbZIP for calibration

## Installation

```bash
git clone https://github.com/Israfil-Hossen/brassica-zip-classifier.git
cd brassica-zip-classifier
pip install -e .
```

Requires Python 3.10 or newer.

## Quick start

```bash
bzc classify --input proteins.fasta --output predictions.tsv
```

## Citation

If you use this tool in published work, please cite:

Hossen MI, Pan Y, Fei Y, Shen R, Wang R, Lan P. Pan-Brassicaceae characterization 
of ZIP transporters identifies a novel Brassica-specific subfamily and allopolyploid 
retention dynamics. (In preparation, 2026)

A Zenodo DOI will be issued at v1.0 release coinciding with manuscript publication.

## References

- Rogers EE, Eide DJ, Guerinot ML (2000). Altered selectivity in an Arabidopsis 
  metal transporter. PNAS 97:12356-12360.
- Zhang T, Liu J, Fellner M, Zhang C, Sui D, Hu J (2017). Crystal structures of a 
  ZIP zinc transporter reveal a binuclear metal center in the transport pathway. 
  Sci Adv 3:e1700344.
- Dubeaux G, Neveu J, Zelazny E, Vert G (2018). Metal sensing by the IRT1 
  transporter-receptor orchestrates its own degradation and plant metal nutrition. 
  Mol Cell 69:953-964.

## License

MIT License (see LICENSE file).

## Author

Md. Israfil Hossen  
Institute of Soil Science, Chinese Academy of Sciences (CAS), Nanjing, China
