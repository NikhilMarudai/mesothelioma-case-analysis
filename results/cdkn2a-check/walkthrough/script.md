# Chromosome 9p walkthrough: narration script

**1. Chromosome 9p in the tumour**

This is a walk through one stretch of chromosome 9 in the tumour's DNA: the short arm, called 9p. It holds two genes that matter in this case, MTAP and CDKN2A. We will build up, from first principles, how the sequencing reads show what happened there.

**2. Two copies in every cell**

Every cell in the body carries two copies of chromosome 9. One came from the mother and one from the father. Here they are drawn in blue and orange.

**3. Where the copies differ**

The two copies are almost identical. But every few thousand letters they differ by a single letter. At those positions, a piece of DNA tells us which parent's copy it came from.

**4. Reads: how many, and which copy**

Sequencing breaks the DNA into short pieces called reads, and places each one back on the chromosome. At any spot we can count two things. How many reads pile up there. And how they split between the blue version and the orange version.

**5. The tissue is a mixture**

One more fact. The piece of tissue that was sequenced is a mixture. About four of every five cells are tumour cells. The rest are normal cells, which always keep both copies.

**6. If the tumour kept both copies**

So what should we see? If the tumour kept both copies, every cell contributes blue and orange. The pile is full height, and the split is 50 / 50.

**7. If the tumour lost one copy**

If the tumour lost one copy, tumour cells contribute only blue. Orange comes only from the normal cells. The pile drops to about 60%, and the split moves to about 83 / 17.

**8. If the tumour lost both copies**

And if the tumour lost both copies, only the normal cells are left to contribute. The pile drops to about a fifth, and the split is 50 / 50 again. Few reads with an even split: that is the fingerprint of a stretch the tumour has deleted completely.

**9. Real reads, left of the deletion**

Now the real data. This window is 600 letters wide and lies to the left of the suspected deletion. Each grey bar is one read. 266 reads cross the marked position: 140 of one version and 126 of the other. A full pile with an even split. Both copies are here.

**10. Real reads, inside the deletion**

This window is inside the suspected deletion, drawn at the same scale. 86 reads, about a third as many, and the split is still roughly even. That is the fingerprint. The tumour has no copy here, and what we see comes from the normal cells.

**11. Real reads, right of the deletion**

To the right of the deletion the pile is tall again, but the split is lopsided: 165 against 33. One parent's version is missing from the tumour here.

**12. Every exon across 26 million letters: depth**

Three exons are not much to go on, so here is every exon across 26 million letters. Each grey bar is the read depth of one exon, and the black line is the running middle value. Single exons scatter a lot. But between 21 and 29 million, the whole line drops to 22%.

**13. Every informative position: the split**

And here is the split at every position where the two copies differ. Inside the low stretch, 27 of 28 positions split evenly. To the left, the split is also even, at full depth. To the right, almost every position is mostly blue.

**14. Reading the two tracks together**

Putting the two tracks together: both copies are present on the left, the tumour has no copy in the middle, and one parental version is missing on the right. On the right, one detail is unsettled. The depth fits a lost copy that was replaced by a duplicate of the other, while the split fits a simple loss. These reads do not cleanly separate those two.

**15. MTAP**

MTAP sits inside the deleted stretch. It belongs to a group of genes that this test sequences much more deeply, so it is compared with other genes of that group. MTAP reads 16% of the typical one, lower than all 19 comparison genes, and its split is even. MTAP is deleted.

**16. CDKN2A: the open question**

CDKN2A is the puzzle. It sits right next to MTAP, inside the same stretch. But its pile is not low: over a thousand reads, split evenly. That would fit two intact copies. It would also fit a gene that this test captures unusually well with only normal-cell DNA left, because genes in this group differ 18-fold in depth for technical reasons alone.

**17. What these reads say, and what they leave open**

So, from these reads alone: the stretch is deleted, MTAP is deleted, and CDKN2A cannot be called either way. Other tests do speak to it. Caris, which compares against its own reference samples, reports it deleted, and the p16 protein it makes is absent on staining. What would settle it from data is how deep this gene normally reads in other tumours run on the same test.
