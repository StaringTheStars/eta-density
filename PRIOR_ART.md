# Prior work and overlap

[Overview](README.md) · [中文导读](notes/README.md) · [Evidence and limitations](REPRODUCING.md)

**Search date · 23 December 2026.** The search found earlier conjectures, exact examples and some overlapping theorems. Within the material reviewed, we did not locate an exact published match for the two level 1 endpoint calculations, the full special-span classifications below, the proposed proof of the complete equality list or the second-order sum. This is a report on a limited search. It cannot certify priority or mathematical correctness.

## What was already known?

| Topic | What the source supplies | What to check in this draft |
| --- | --- | --- |
| Level 1, homogeneous forms | [Bellaïche's 2012 lecture, p. 113](https://people.brandeis.edu/~jbellaic/mod2columbiabeamer.pdf#page=113) includes a low-order assertion. [CMM §4.1](https://link.springer.com/article/10.1007/s40687-025-00507-9) records the general prediction as an expectation. [Medvedovsky's recollection, p. 12](https://www.math.mcgill.ca/~darmon/pub/Articles/Tributes/5.Bellaiche/bellaiche.pdf#page=12) provides historical context. | The [two examples](notes/trace/counter.md) have order 6 in the slide's convention. Check the grading, special subspace and normalization before interpreting the conflict. The [sharp bound](notes/trace/sharp.md) has a separate argument. |
| Special powers of the discriminant | [Bellaïche, Example 1.2.2](https://people.brandeis.edu/~jbellaic/preprint/Densitymodp15.pdf#page=6) refers to a 2013 letter. [CMM, note 10](https://link.springer.com/content/pdf/10.1007/s40687-025-00507-9.pdf#page=35) credits earlier unpublished work on the dihedral classification. | [G30](notes/trace/pure.md) asks for membership in the **linear span** of two subspaces. The dihedral exhaustion has prior attribution. |
| The eta maximum | [CMM §1.3, p. 6](https://link.springer.com/content/pdf/10.1007/s40687-025-00507-9.pdf#page=6) reports the six indices and conjectures exclusivity. [Table 1 and Remark 1.4](https://link.springer.com/content/pdf/10.1007/s40687-025-00507-9.pdf#page=8) already give small values, including $D(72)=D(120)=1/4$ and $D(80)=1/8$. | [N24](notes/trace/level_proof.md) and [N30](notes/trace/asymptotic.md) propose a uniform argument. The six indices and these small values belong to the existing literature. Two empirical remarks after Theorem D should be read alongside the table. Theorem D itself does not assert those two bounds. |
| Level 9 | [CMM, Remark 6.4](https://link.springer.com/content/pdf/10.1007/s40687-025-00507-9.pdf#page=31) suggests the three families together with 1. | [N20](notes/trace/special9.md) fixes the meaning of special for the subspace $W$. [N23](notes/trace/level_proof.md) gives eleven further powers in the span. |
| Level 9 overlapping theorem | [Axiom Math, Theorem 11.1](https://hexagonmath.org/pdf/2612.06195v1#page=37) gives density $1/16$ among all primes for grades 5 and 11 modulo 24 under $T_7T_{13}f\ne0$. [Corollary 11.3](https://hexagonmath.org/pdf/2612.06195v1#page=40) and [§12](https://hexagonmath.org/pdf/2612.06195v1#page=41) include joint distributions and a kernel calculation. | This overlaps [the grade calculations](notes/sources/nine.md). No priority is claimed for these cases. The preprint identifier is from Hexagon. |
| Averages | [CMM, Remark 7.3 and Table 2](https://link.springer.com/content/pdf/10.1007/s40687-025-00507-9.pdf#page=35) discuss typical values by residue class and expected frequencies. | [N33–N36](notes/trace/asymptotic.md) distinguish weak convergence, bounds on exact hits and the logarithmic correction to a sum. |

**Version detail.** The rendering of the cyclotomic list in [an earlier version of Example 1.2.2](https://arxiv.org/html/1505.01216) starts with 13. The [author's PDF](https://people.brandeis.edu/~jbellaic/preprint/Densitymodp15.pdf#page=6) and [lecture, p. 95](https://people.brandeis.edu/~jbellaic/mod2columbiabeamer.pdf#page=95) separate 1 and 3. That textual difference does not settle membership of the thirteenth power in the full span.

## Search coverage and gaps

We compared the journal version of [CMM](https://link.springer.com/article/10.1007/s40687-025-00507-9) with its [preprint](https://arxiv.org/abs/2411.17638), checked related author materials and searched article titles, abstracts and full texts where accessible. Search terms included the author names, *eta powers*, *special modular forms modulo 2*, *prime density*, *dihedral*, the two fractions, the six equality indices and the coefficient $257/768$. Adjacent work includes [Zheng on partition parity](https://hexagonmath.org/2612.05886v1) and [Wang on lacunarity](https://arxiv.org/abs/2612.24994). Their counting questions differ from the prime-density average here.

We checked the [OpenAI mathematics index](https://github.com/openai/math/blob/main/CONTENTS.md) and [overview](https://github.com/openai/math/blob/main/overview.tex), and screened the 41 local Lean statements corresponding to the [Waterloo list](https://www.math.uwaterloo.ca/~mrubinst/alpoge_41_statements/). This was a title, abstract or statement check. It did not cover every proof. Additional searches reached only public listings or indexed pages for [Shoal](https://shoal.club/), [Prove2Me](https://prove2.me/), [Ansätze](https://ansatze.ai/), [Goldbach](https://www.goldbach.tech/) and [Left to Solve](https://lefttosolve.com/). The [HEE page](https://jweihe.github.io/hee) could not be inspected directly.

For [Bellaïche's posthumous paper](https://doi.org/10.2140/tunis.2025.7.453) we had abstract-level information and statements reproduced by CMM. We did not check the complete correspondence or unpublished proofs. Different notation, inaccessible texts and unindexed manuscripts leave room for earlier matches.

## 中文摘要

已有工作包括六个取等指标的猜想、若干精确数值、一级二面体纯幂的分类记录，以及九级两个分量在特定条件下的密度定理。本稿值得外部读者核对的是两个端点、张成空间中的完整分类、排除其余取等指标的论证，以及平均和的对数修正项。此次检索未见这些主张的完全相同证明或结论组合。检索有覆盖范围，不能据此认定首创。
