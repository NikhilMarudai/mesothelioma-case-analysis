# The TEAD signature and the Hippo-YAP pathway: narrated explanation: script

**1. The pathway**

Start with the pathway itself. The Hippo pathway is a brake on growth. Two enzymes called LATS1 and LATS2 put a chemical tag on the proteins YAP and TAZ. Tagged, they are kept out of the nucleus and broken down, so the growth genes stay quiet.

**2. The pathway**

This tumour has lost LATS1. With less tagging, YAP gets into the nucleus, binds a protein called TEAD, and together they switch growth genes on. So losing LATS1 does not raise the Hippo pathway. It weakens the brake, which raises YAP and TEAD activity.

**3. What the TEAD signature is**

We cannot see where YAP sits from RNA data. What we can see is the set of genes that TEAD controls. A published study lists 249 genes that rise when YAP and TEAD are active, and 233 that fall.

**4. What the TEAD signature is**

The TEAD signature score asks: within this one tumour, do the risers rank high and the fallers rank low? It is a readout of the pathway's output. It is not a direct measurement of the pathway.

**5. The problem: three kinds of distortion**

Now the problem. The Caris RNA data is distorted in three ways. First, about 720 cancer genes are inflated about six-fold. We removed them. Second, those genes take so much of the signal that everything else is squeezed down. Our scores use ranks, and a uniform squeeze does not change ranks.

**6. The problem: three kinds of distortion**

The third is the hard one. Every gene is fished out by its own probes, so every gene is over-counted or under-counted by some unknown amount. This cannot be removed. We handle it by filtering, by averaging, and by testing.

**7. Layer three: why averaging helps**

Here is why averaging helps. Any single gene could be off by a lot, in either direction. But across 482 genes, the errors up and the errors down largely cancel, and the average lands close to the truth.

**8. Layer three: why averaging helps**

That only fails if the errors happen to line up with the gene list. So we tested whether they do.

**9. Layer three: two tests**

Test one. A public study sequenced 372 tumours both ways: by probe capture, and by the standard method. Capture changed the TEAD score by about one hundredth in either direction, centred on zero. This tumour sits six to seven hundredths above a typical mesothelioma.

**10. Layer three: two tests**

Test two. A pancreatic tumour run on the same Caris test scores at the twelfth percentile of pancreatic tumours. If the Caris method pushed this score up, that control would be high too. It is low.

**11. The result**

With that in place, the result. Among mesotheliomas in three separate cohorts, this tumour's TEAD score is at the 93rd, 95th and 99th percentile.

**12. The result**

Removing the inflated genes barely moved it. So the bias is not what makes the score high. The remaining question is how much a high score proves.

**13. Why it is still not strong evidence**

And here it is weaker. In this tumour, random gene lists often look extreme too. A random list beats the real one eight to fourteen times in a hundred, and the usual bar is fewer than five.

**14. Why it is still not strong evidence**

Second, a quarter to nearly half of the score comes from epithelial genes being low. That is the same signal that makes the tumour look sarcomatoid-leaning, not separate evidence of YAP activity.

**15. Why it is still not strong evidence**

Third, the four classic YAP target genes are not all raised. One is clearly high, two are middling, and one is low. That does not contradict the signature. It just does not add to it.

**16. Where that leaves it**

So, does it lean towards the Hippo-YAP pathway being switched on? Yes, it leans that way. The LATS1 mutation is in the DNA and is unaffected by the RNA bias, and the TEAD score is high in a way the sequencing method does not explain.

**17. Where that leaves it**

But it is not confirmed. The score does not clearly beat chance, the classic targets are not all raised, the backup enzyme LATS2 may still work, and NF2 is intact. A YAP protein stain on the tissue would measure it directly.
