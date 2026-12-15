# -*- coding: utf-8 -*-
"""
Created on Tue Dec 15 11:23:56 2026
Cancer normal tissue data preprocessing

1. Load Xena phenotype metadata.
2. Define TCGA tumor sample groups.
3. Define TCGA adjacent normal sample groups.
4. Define GTEx normal tissue groups.
5. Load gene expression matrix in chunks.
6. Convert logarithmic expression into linear TPM.
7. Resolve gene identifiers.
8. Remove non-protein-coding genes.
9. Calculate normal tissue statistics.
10. Calculate tumor expression statistics.
11. Calculate tumor–normal fold changes.
12. Integrate HPA protein evidence.
13. Apply configurable specificity criteria.
14. Export processed database.
"""

