\# brassica-zip-classifier



A Brassicaceae-calibrated metal selectivity classifier for plant ZIP transporter family (ZRT/IRT-like Proteins).



\## Overview



This tool classifies plant ZIP transporter sequences into predicted metal selectivity categories (broad Fe/Mn/Zn, Zn-selective, Fe/Mn-selective, divergent) using residue-based criteria anchored on the Rogers (2000) and Zhang (2017) coordination frameworks.



The classifier was calibrated against 14 functionally characterized Arabidopsis thaliana ZIPs and validated against the AlphaFold-predicted AtIRT1 structure. External validation on rice OsZIPs documents lineage-specific tolerance, motivating the Brassicaceae-restricted scope.



\## Features



\- Pfam multi-domain quality control: distinguishes genuine ZIP transporters from sequences coincidentally matching the ZIP domain

\- Residue-based selectivity classifier: predicts Fe/Mn/Zn capability from 12 conserved coordination positions

\- Transceptor motif scanning: detects regulatory features described by Dubeaux et al. (2018)

\- Reference dataset bundled: 14 AtZIPs + AtIRT1 + BbZIP for calibration



\## Installation



&#x20;   git clone https://github.com/Israfil-Hossen/brassica-zip-classifier.git

&#x20;   cd brassica-zip-classifier

&#x20;   pip install -e .



Requires Python 3.10 or newer.



\## Quick start



&#x20;   bzc classify --input proteins.fasta --output predictions.tsv



\## Citation



If you use this tool in published work, please cite:



Hossen et al. (in preparation). Genome-wide characterization of ZIP transporters identifies candidate determinants of Fe/Zn selectivity and cadmium exclusion in Brassica napus L.



A Zenodo DOI will be issued at v1.0 release.



\## References



Rogers EE, Eide DJ, Guerinot ML (2000). Altered selectivity in an Arabidopsis metal transporter. PNAS 97:12356-12360.



Zhang T, Liu J, Fellner M, Zhang C, Sui D, Hu J (2017). Crystal structures of a ZIP zinc transporter reveal a binuclear metal center in the transport pathway. Sci Adv 3:e1700344.



Dubeaux G, Neveu J, Zelazny E, Vert G (2018). Metal sensing by the IRT1 transporter-receptor orchestrates its own degradation and plant metal nutrition. Mol Cell 69:953-964.



\## License



MIT License (see LICENSE file).



\## Author



Md. Israfil Hossen

Institute of Soil Science, Chinese Academy of Sciences (CAS), Nanjing, China

