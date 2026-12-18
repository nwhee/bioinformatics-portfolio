analysis
BI_Claude_prompt
summary

Hi Jonathan. I'm going to run your technical screen today. I've been doing bulk and single-cell RNA-seq analysis for about fifteen years, mostly in academic cores and now on the computational side here. I've read through your R Markdown and your summary. Fair warning: I'll be asking you to explain specific choices you made, and I'll push on answers that sound right but aren't backed up. Don't take it personally. I just want to see how you think.

Let's start with the data rather than the code.

Your summary describes the experiment as four "untreated" and three "treated" Drosophila samples. What actually is the treatment here? What was done to the treated samples, and what was the biological question the original experimenters were trying to answer?

---

For the treated groups, the researchers used RNAi to knock down the Pasilla gene. I don't quite remember the function of the Pasilla gene and the biological question, but I know that I can go back to the dataset to find the answer.

---

Checking the pasilla knockdown's known biological role.

Good, that's correct about the RNAi knockdown. I'll note that the function and the biological question weren't something you had on hand. In a real interview, expect to be asked that, because it shapes how you read every result downstream.

Here's a follow-up that stays with the data. If the treatment is an RNAi knockdown of one specific gene, there's a very direct check you could run on your own results to confirm the experiment worked the way it was supposed to. You don't mention doing it anywhere in your report.

What is that check, and what would you expect to see if the knockdown was successful?

---

It would be possible to check by specifically looking at the expression of that gene, and you would expect lower expression in the treated samples. I sort of did this indirectly in my analysis, since the pasilla gene was one of the 50 genes shown in the heatmap, and there was a decrease in expression for the treated samples. I will note that the gene name might have been added as part of the preparation for making the heatmap; before then, it likely would have been more difficult to identify the exact gene.

---

That's the right check, and it's good that you noticed it in the heatmap. Let me push on the word "indirectly," though.

Your heatmap shows row-wise z-scores of normalized counts. So, for the pasilla row, you can see that the treated samples are lower than the untreated ones.

What does a z-score heatmap not tell you about that knockdown? Suppose a collaborator asks you, "How well did the RNAi work?" Where in your analysis would you go to give them a real answer, and what number or numbers would you report?

---

The heatmap doesn't tell you the exact magnitude of difference in expression. I could go to the res object from running results(dds) and find the specific values (mean, log fold change, adjusted p-value) for the pasilla gene.

---

Good. That's the right place, and a fold change from res is what a collaborator would want. One quick follow-up to make sure the number would mean something to you when you saw it.

Say the pasilla row in res showed a log2 fold change of about −2.2. In plain terms, roughly how much pasilla expression is left in the treated samples compared with untreated? Is that a knockdown you'd call strong, moderate, or weak?

---

That would mean the treated samples have around a quarter of the pasilla expression compared to the untreated (I'm estimating what 1/(2^2.2) would approximately be). I would consider that a moderate to strong expression, though that would depend on the context. I'm not sure what the expected pasilla knockdown is, though I would guess that the researchers might say something to that effect for their dataset.

---

Checking the halving-time arithmetic and its rounded figures.

That's right. 2^−2.2 is about 0.22, so roughly a 78% reduction, and "around a quarter" is a perfectly good mental estimate. I agree that context matters for calling it strong or weak. Let's move to the code.

You filtered genes with rowSums(counts(dds)) >= 10. Your report says low-count genes "do not add much information." I want to know about that specific threshold.

Why 10, and why a sum across all seven samples rather than some other rule? Think about it concretely: what kind of gene would pass your filter even though it's barely expressed in most of your samples?

---

The 10 threshold was carried over from one of the example pipelines used in my genome analysis course. I understand that it is a bit of an arbitrary threshold, though its main point is to remove genes that are not expressed much at all, hence looking at the sum of all seven samples. If I were to redo this, then I would take a closer look at the data to determine a more-informed threshold that would better filter the data.

I think that a gene that is expressed just enough in one sample to pass the threshold would continue on in the analysis even though it is not expressed in the other samples. This would leave the door open for an error in one sample to sort of "override" the lack of expression in the other samples.

---

Honest answer, and your example is exactly right. One sample with a dozen reads and six zeros would pass. I appreciate you saying where the threshold came from rather than inventing a justification.

I'm going to push on whether the threshold matters as much as you think. You applied this filter before running DESeq() and results().

Did your pre-filter actually change which genes ended up with padj < 0.05? Put differently, is anything else in the results() step already deciding which low-count genes get tested for multiple comparisons? If you're not sure, tell me how you'd find out.

---

I'm not sure if the pre-filter changed which genes ended up with significant padj. I could check by running both options (one pre-filter, one post-filter) and comparing the different results output. There is the correction that is run to produce the adjusted p-value (I'm fairly sure it isn't Bonferroni, but the two-part name is eluding me right now), which would affect the genes that have padj < 0.05. 

I will say that I initially ran the filter after DESeq, and I remember that it slightly changed the heatmap. There was one gene in one sample that showed a negative z-score where the whole cluster around it showed positive z-scores. I remember that specifically because I thought it could be a good gene to look at more closely, but the "anomaly" disappeared when I ran the filter before DESeq.

---

That's a useful detail, and it's exactly the kind of thing I want to dig into. I'll note that you couldn't recall the name of the correction method, and I'll leave the question of what else results() does for the end.

Here's what interests me. Filtering low-count genes after DESeq() just removes rows from a finished result. Filtering before DESeq() means those genes are present or absent while the model is being fit. You saw the heatmap change depending on which you did.

Which steps inside DESeq() use information pooled across all genes, so that adding or removing a few thousand low-count genes could shift the results for the genes you actually care about? And when that anomalous gene disappeared, did you figure out why? Did it drop out of the top 50, or did its values change?

---

When the anomalogous gene disappeared, I didn't look into it much. I hadn't noted down the gene name, and I didn't go back to compare, so I'm not sure how the values changed, though I could go back now to check by looking at the heatmap and results.

For DESeq, I have learned about the different steps that are involved in building the model. I don't think about them much when actually using DESeq, so it's not fresh in my memory. Apologies about that. I know precisely what class paper to review to refresh my memory, though.

---

No need to apologize. I'd rather hear "I don't remember" than a guess dressed up as an answer. I'll note that the internals of DESeq() aren't fresh for you, and I'll come back to it at the end. Let's move on.

Your design formula is ~ type + condition. Your summary says library type was "also a source of variation," and the PCA colored by type supports that. Including type is a reasonable call. I want to know whether you checked if you could include it.

Without looking anything up, how are the single-read and paired-end libraries distributed across your untreated and treated groups? Why does that distribution matter for whether ~ type + condition gives you a trustworthy estimate of the treatment effect?

---

I remember that both untreated and treated groups had both single-read and paired-end libraries. I don't remember the exact distribution, but it was mostly even (granted, sample sizes of 3 and 4 don't allow for too much skew). Since both groups have both types of reads, the effect of the type would likely be shared for the groups. At the very least, the effect would be more similar than if only one group had paired-end reads, for example, where the effect of the type could get muddled with the effect of the treatment.

I did initially run the formula as just condition. When I saw the second PCA plot showing that type was a source of variation, I wanted to see if that would hold if I added type in the formula.

---

Judging the reasoning on the confounding question.

That's the right reasoning. If all the paired-end libraries were in one group, type and treatment would be confounded, and no formula could separate them. For the record, it's 2 single-read and 2 paired-end in untreated, and 1 single-read and 2 paired-end in treated. It's not perfectly balanced, but both conditions have both types, so the model can estimate them separately.

Now your last sentence caught my attention. You said you added type to the formula to see whether the variation "would hold." So, concretely: when you changed the design from ~ condition to ~ type + condition, what changed in your two PCA plots? Look at your code. Should anything have changed?

---

If I'm remembering correctly, after I added type to the formula, there was slightly less variation (some of the points from one group on the graph moved closer to the points from the other group), but it was still clear that the type was a source of variation on PC2. I would expect some change, but not too much, given that condition was still the variable of focus for both run-throughs.

---

Checking whether the variance-stabilizing transform changes the PCA.

Let me ask it a different way. Look at the line that produces the data your PCA is built from:

r
vsd <- vst(dds, blind = TRUE)

What does blind = TRUE mean? Given that, does the design formula you put into dds have any influence on vsd, and therefore on your PCA plots?

---

blind = TRUE means to ignore the experimental conditions, which is used to ensure that the PCA plot is "unbiased", in a sense. Now that you point it out, that would mean that the formula in dds wouldn't have an effect on vsd and the PCA plots. I do think adding type into the formula still helped with building the model, but I agree that it didn't have an effect on the PCA plots.

---

Good. That's the correct conclusion, and you reached it yourself. Whatever differences you remember seeing between the two runs, they didn't come from the design formula. That's worth keeping in mind. When you remember something changing and can't reconstruct why, the reason is often something other than what you assume. Let's look at the heatmap.

In your code, the comment says you're selecting "the 50 most differentially expressed genes." Your summary calls them the "50 highest-scoring genes." What you actually did was sort by padj and take the top 50.

Is "smallest adjusted p-value" the same thing as "most differentially expressed"? Describe a gene that would sit near the top of your list by padj but would not be near the top if you ranked by size of change, and the opposite case too.

---

Hm, I see that my wording was not as precise as I would like it to be. "Smallest adjusted p-value" is not necessarily the same as "most differentially expressed." In general, p-value reflects the probability that the difference seen is due to random chance, while the most differentially expressed gene would have the greatest magnitude in change between untreated and treated. The two are definitely related, though.

I'm thinking that a gene with the highest overall change in expression but high variance between samples would be most differentially expressed but have a higher padj. On the other hand, I think a gene with relatively less overall change in expression but perfect consistency between samples would have a lower padj. There might also be some factors in the correction that I'm not considering.

---

Both of those examples are right. Consistency across replicates drives significance as much as the size of the change does. There's one more factor that matters a lot in count data, and it shows up in your MA plot, so let's go there next.

Your MA plot uses res directly. Your summary says it shows that "significant changes occur for both up and down-regulated genes."

Think about the left side of that plot, where mean normalized counts are low. What do the log2 fold changes of those genes tend to look like compared with genes on the right? Why does that happen? There's a standard DESeq2 step you didn't run that's designed to deal with it. Do you know what it is, and when you'd want it?

---

The log2 fold change of the genes on the left side seem to show more variance, while the genes on the right side have less variance and generally have a lesser magnitude of change. I think that happens partly because with less counts, it is sort of like having a smaller sample size (in a way) and so there is more possibility for variance. As the mean number of counts increases, the potential for higher log fold change decreases, and so a higher proportion of genes have lower magnitude of log fold change. I'm guessing the DESeq2 step has something to do with normalizing the log fold change for different count values. It would be useful for situations like this with a wide variety in the mean number of counts.

---

You've got the core of it. Low counts mean noisier fold-change estimates, so the left side fans out. I'll note that the name and mechanism of the step weren't something you knew, and I'll fill it in at the end.

Last question, and it goes back to the biology you didn't have on hand at the start. I'll give you the missing piece now: pasilla encodes an RNA-binding protein, and its main known role is regulating alternative splicing. It's the fly ortholog of the mammalian NOVA proteins.

With that in mind, look at what your entire analysis was built on: a table of counts per gene. What kind of effect from knocking down a splicing regulator could your analysis miss completely, even if it were large? What would you need to do differently, starting from the raw data, to detect it?

---

I think the table of counts per gene reflects the number of reads for each gene, but not where exactly those reads fall along the gene. That becomes relevant when a splicing regulator (pasilla) gets knocked down, since I'm guessing the splicing will vary more with less regulation. There will be more variance in what parts of the sequence are removed as introns and which are kept as exons, which will affect how much sequences are expressed. A gene could get completely removed or added in, but those would be evident in the counts table. What might be less obvious, however, is if parts of a gene are cut out or added in, so not the whole gene is expressed. That would likely not result in a functional protein, or at least not the intended version, but it might not be caught by the counts table if the overall number of reads stays the same. To catch something like that, you could take the raw sequences and, after preparing them and indexing and aligning, find the number of reads at each individual site, not just for the gene as a whole.

---

That's the right idea. The answer I'd be looking for is isoform switching: a gene can keep the same total read count while shifting which exons it includes, and a gene-level table can't see that at all. Two parts of your answer need tightening, though. Knocking down a splicing regulator doesn't make splicing more random. It shifts specific exon-inclusion events in specific directions, because pasilla normally binds particular sites to promote or repress particular exons. And splicing doesn't add or remove whole genes. The tools for this are exon-level counting with DEXSeq, junction-based methods like rMATS or LeafCutter, or transcript-level quantification (Salmon) followed by differential transcript usage. This dataset is from Brooks et al. (2011, Genome Research), and it's the example dataset in the DEXSeq vignette precisely because the interesting biology is in the splicing. A gene-level DGE analysis of it is a valid exercise, but it's not the question the experiment was designed to answer.

That's the end of the questions. Here's the explanation I held back, followed by my assessment.

What I deferred

What results() does to low-count genes. By default, results() runs independent filtering. It drops genes with low mean normalized counts from the multiple-testing correction, choosing the cutoff that maximizes the number of discoveries, and gives those genes padj = NA. The correction itself is Benjamini–Hochberg, which controls the false discovery rate. This means your rowSums >= 10 pre-filter mostly saves memory and runtime. It has little effect on which genes come out significant. It also means your na.omit(res) silently dropped two kinds of genes: those removed by independent filtering, and those flagged as count outliers by Cook's distance. That's fine, but you should know it's happening.

Which steps of DESeq() pool across genes. There are two. First, size factors are estimated with the median-of-ratios method, which uses only genes with no zero counts, so filtering low-count genes barely changes them. Second, dispersion estimation fits a trend of dispersion against mean across all genes and then shrinks each gene's estimate toward that trend. Changing which genes are present changes the trend slightly, which nudges p-values. That's enough to reshuffle genes near the cutoff of a top-50 list. My best guess is that your anomalous gene simply dropped out of the top 50, but you'd need to check to know.

What a p-value is. You described it as the probability that the difference is due to chance. It's actually the probability of seeing a difference at least that large if there were no true difference. That distinction comes up in interviews.

Expression level and power. For the same fold change, a highly expressed gene gets a smaller p-value than a lowly expressed one, because there's more data behind the estimate. That's the factor I hinted was missing from your padj-versus-effect-size answer.

The MA plot and lfcShrink(). The left side fans out because low counts give noisy fold-change estimates. It isn't that highly expressed genes have less room to change. lfcShrink() (preferably with type = "apeglm") shrinks each fold change toward zero in proportion to its uncertainty. Use it whenever you rank genes by fold change or display fold changes in plots. It's a shrinkage step, not a normalization step.

One more on the heatmap. You computed z-scores from normalized counts on a linear scale. That lets a single high sample dominate a row. The conventional choice is to compute z-scores from the VST values, which you already had.

Assessment

What you explained well:

Confounding in the design. You correctly explained why ~ type + condition is only estimable because both library types appear in both conditions, and what would go wrong if they didn't. That's design reasoning, not recipe-following.
The limits of your own ranking and data structure. Your examples separating padj from effect size were correct, and you got the core of the gene-level-counts limitation without prompting. When I pointed you at blind = TRUE, you reasoned to the right conclusion rather than defending your earlier claim.

What you did not explain well:

What DESeq2 actually does. You couldn't describe the steps inside DESeq(), name Benjamini–Hochberg, explain independent filtering, or name lfcShrink(). Together, those are the core of the tool you built the analysis on. This is the clearest sign of following a recipe, and a real interviewer will probe it.
Checking what you observe. Several times you saw something and didn't verify it. The anomalous gene went unexamined. Your memory of the PCA changing turned out to be wrong. The knockdown check happened only because pasilla landed in your heatmap. Your filter threshold was inherited from a course pipeline. Each is minor on its own, but together they show a pattern of accepting results rather than interrogating them. Your summary's wording ("50 highest-scoring," "most differentially expressed") was loose in the same way.

You also didn't know what pasilla does or what the experiment was designed to test. Look that up before any interview based on this dataset.

What to go learn: Read the DESeq2 paper (Love, Huber & Anders, 2014, Genome Biology) alongside the DESeq2 vignette, until you can explain each step from raw counts to padj in your own words: size factors, dispersion estimation and shrinkage, the Wald test, Cook's distance, independent filtering, BH correction, and LFC shrinkage. Then rerun your analysis and, at each step, predict what will change before you change anything.

You were honest when you didn't know something, and you reasoned well when given a concrete lever. That will serve you well. Close the gap on the tool internals, and get in the habit of verifying before you write a claim down.
