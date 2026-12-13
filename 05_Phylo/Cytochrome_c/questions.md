# Questions

a. Look for substitutions in the alignment. Are they in particular regions, and what might that suggest about functional constraints?
Some of the substitutions are scattered, but some are located in regions in the middle (positions 44-62 and 81-92) and the end. For the regions with relatively many substitutions, that might reflect areas that are either not as important or need to change over time. Regions that are conserved would reflect areas that have an important role and need to stay the same.  

b. Which pair of species is most similar, and which is most divergent — does that match your prediction?
The most similar pairs are horse and donkey, human and macaque, and chicken and penguin, which makes sense since those are similar animals. The most dissimilar pair is yeat and turtle, which also makes sense. Yeast is probably the most obvious one, and the other animal could have been any of them.

a. Considering the lecture content on phylogenetics, is this a character-based or distance-based method?
PhyML is a character-based method.

b. What is the LG model?
LG is an amino-acid replacement matrix that estimates how likely one amino acid is to mutate into another over evolutionary time and helps infer protein phylogenies. 

c. How might the choice of model could affect your tree?
Depending on the model's assumptions, the branch length and topology can change. More specialized models might produce more accurate trees.

7. Write a few lines interpreting your results (for the tree).
The clades somewhat reflect the groupings I expected. The birds are all together, but I'm not sure why turtles are with them. The largest clade makes sense with the mostly four-footed land animal group. Humans and macaques make sense, but snakes feel a little out of place.
Update: I rerooted the tree to have yeast as the outgroup.
It seems like nodes between specific animals have more support, while nodes that connect multiple species are weaker. Donkey and horse and the birds have the strongest bootstrap support. Birds + turtle, the node between ~primates + four-footed animals, and the node between rabbit and everything else in its clade have the weakest support.
The cartoon tree in the slides has generally the same clades with some rearrangements. One difference is snake, which is the outgroup in the cartoon tree.

# What was done
The data was protein sequences that were homologs for human cytochrome_c for various species. The sequences were retrieved using BLASTp. The sequences were pasted in Clustal Omega, which produced an alignment showing how the sequences compared at each position. PhyML (maximum-likelihood analysis program) with the LG model was run on the alignment to produce a tree, which was rendered in FigTree. The tree generally matched the example tree in the slides, with a few differences, indicating that the tree should be mostly accurate.
