#**SAMEDriver: A Subcellular-Aware Framework Integrating Mutation Entropy and Network Centrality for Cancer Driver Gene Identification**

You can run **SAMEDriver.R** directly after preparing the required input data. The implementation integrates somatic mutation data, a functional interaction network, and protein subcellular localization information. The main steps of SAMEDriver are as follows:

**Step 1: Data loading and preprocessing.** Load the somatic mutation matrix, functional interaction network, and subcellular localization annotations. Gene names and sample identifiers are standardized, and common genes shared by the mutation matrix and interaction network are extracted.

**Step 2: Construction of mutation subnetworks.** Genes are assigned to 11 subcellular compartments according to their localization annotations. Genes without available localization information are assigned to an additional unassigned subnetwork.

**Step 3: Calculation of mutation entropy.** Self-Entropy (SE) and Mutual-Exclusivity Entropy (ME) are calculated to characterize individual gene mutation information and local intergenic mutation patterns, respectively.

**Step 4: Adaptive weighting and local smoothing.** Mutual-exclusivity scores are normalized within each subnetwork. A PageRank-based smoothing mechanism is applied to isolated nodes, and subnetwork-specific adaptive weights are calculated to integrate SE and ME.

**Step 5: Gene scoring and prioritization.** The integrated entropy scores are combined with global PageRank centrality to calculate subnetwork-level gene scores. Scores across corresponding subnetworks are aggregated to obtain the final gene ranking.
