# Supplement above the automatic dispatch threshold

Added 28 December after the first 130 main panels had run. The reason is
sample size. The automatic GWAS dispatcher switches at 5,000 people.
Keep the same 22-group layout, reference and linked sibling transmissions.
Use 32 new replicates. Each joins three independent draws from the phased
reference (simulation indices starting at 10,000), with no pairs across
draws. This gives 6,144 people and 1,536 sibling pairs per panel. Discard
their original traits. Draw the new joint trait as in the main design
except that each target now contributes 0.005/3 before LD, so that its
signal need not saturate. Assign the remaining genetic variance out of
0.5 to the 256 background variants. Use an independent phenotype stream
(81228, replicate). Compare the automatic default with the explicit
retrospective test and all pairs. Apply the same validity checks, rejection
and matched detection endpoints and uncertainty procedure. Use this as a
separate check, with no change to the original results or decision rules.
