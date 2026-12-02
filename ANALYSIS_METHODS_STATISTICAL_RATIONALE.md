# Complete Statistical Analysis Description and Rationale

## Scope and reporting conventions

This document describes the analyses implemented in the July 2026 unified NMR pipeline. It distinguishes the **analysis population** from the **model-specific complete-case sample**. The prepared participant-level dataset contained 3,636 observations classified as Rural (n = 1,723) or Urban (n = 1,913), but N varied across outcomes because models used observations with complete, finite values for the outcome and required covariates. Therefore, the N printed in each saved result is the relevant denominator for that estimate; a single cohort-wide N should not be substituted for it.

Unless otherwise stated, Rural was the reference category. A positive lifestyle coefficient therefore means a higher adjusted outcome in Urban participants, and a negative coefficient means a higher adjusted outcome in Rural participants. Confidence intervals quantify sampling uncertainty under the fitted model; p-values measure compatibility with a null effect under the model and are not effect sizes or posterior probabilities. Statistical validity here means that the chosen estimand, model, multiplicity rule, and diagnostics are appropriate to the stated question. It does not eliminate confounding, measurement error, selection bias, or the limitations of cross-sectional data.

## 1. Data preparation, quality control, and transformation

The primary NMR workflow selected the prespecified clinical, lipoprotein, lipid-composition, fatty-acid, inflammation, demographic, and lifestyle variables from the raw dataset. Lifestyle labels were standardized to the two levels Rural and Urban. NMR outcomes used in the principal regression analyses were log10 transformed and z standardized after the retained interquartile-range quality-control procedure. If the transformed outcome is (Y), standardization was

\[
Z_i=\frac{Y_i-\bar Y}{s_Y},
\]

so a regression coefficient is interpretable in outcome standard-deviation units. Log transformation reduces right skew and converts multiplicative differences on the original scale into additive differences on the transformed scale. Standardization allows effect magnitudes to be compared across metabolites measured in different units. The IQR rule used the conventional fences

\[
[Q_1-1.5(Q_3-Q_1),\;Q_3+1.5(Q_3-Q_1)].
\]

The retained preprocessing applies the documented exclusion once before and once after transformation. This limits the leverage of extreme measurements while retaining a deterministic, reproducible rule. It should be understood as quality control rather than evidence that residuals are perfectly Gaussian.

## 2. Lifestyle-wide NMR association scan (volcano analysis)

### Question and model

The primary scan asked which circulating clinical and NMR traits differed between Urban and Rural participants after accounting for age and sex. Each of 123 outcomes was analyzed separately using

\[
Z_{ij}=\beta_{0j}+\beta_{1j}I(\text{Urban}_i)+
\sum_{k=1}^{3}\gamma_{kj}B_k(\text{Age}_i)+\delta_j I(\text{Male}_i)+\varepsilon_{ij},
\]

where (B_k(\text{Age})) are the three basis functions of a natural cubic spline with three degrees of freedom. The estimand (eta_{1j}) is the adjusted Urban-minus-Rural mean difference in SD units. A spline was efficient because it allowed a smooth nonlinear age association without estimating a separate parameter for every age or forcing strict linearity.

Heteroskedasticity-consistent HC3 standard errors were used. In matrix notation, the HC3 sandwich covariance estimator is

\[
\widehat{\mathrm{Var}}_{HC3}(\hat\beta)=
(X'X)^{-1}X'\operatorname{diag}\left(\frac{e_i^2}{(1-h_{ii})^2}\right)X(X'X)^{-1},
\]

where (e_i) is the residual and (h_{ii}) is leverage. HC3 is especially useful when outcome variances differ across covariate patterns or influential observations exist.

### Sample size and multiplicity

Outcome-specific complete-case N ranged from 353 to 2,480 (Rural n = 104–997; Urban n = 224–1,483). There were 123 tests. Ninety nominal p-values were below .05. Family-wise error was controlled by Bonferroni correction,

\[
p_{adj,j}=\min(123p_j,1),
\]

and 60 associations remained significant at adjusted p < .05. Bonferroni was conservative but directly answered the confirmatory question of whether any outcome in the full scan was associated while controlling the probability of at least one false positive.

## 3. Lifestyle-by-sex and lifestyle-by-age effect modification

The interaction analyses asked whether the Urban-Rural contrast varied by sex or age. For sex, the full model included lifestyle, sex, age adjustment, and the lifestyle-by-sex product term; it was compared with the corresponding reduced model without the interaction. For age, the full model allowed lifestyle to interact with the spline representation of age and was compared with the reduced main-effects model. For nested models, the likelihood-ratio statistic was

\[
D=2\{\ell(\widehat\theta_{full})-\ell(\widehat\theta_{reduced})\},
\]

and was evaluated against a chi-square distribution with degrees of freedom equal to the number of added interaction parameters. Each table contains 179 metabolite tests. Estimated marginal means were saved for interpretable group contrasts. Testing the interaction jointly is preferable to interpreting visually different subgroup p-values: it directly tests whether coefficients differ.

## 4. Bootstrap stability analysis

Six clinical biomarkers were evaluated under base and interaction models using 10,000 stratified bootstrap resamples of target size n = 700. Available complete-case pools ranged from 922 to 2,507. Sampling preserved the observed Lifestyle-by-Sex strata and approximately preserved lifestyle proportions, which prevented repeated samples from drifting to implausible demographic composition.

For bootstrap replicate (b), the model produced (hat\beta^{*(b)}). The reported point estimate was the bootstrap median and the interval was formed from empirical quantiles:

\[
\widetilde\beta^*=\operatorname{median}_{b=1}^{10000}(\hat\beta^{*(b)}),\qquad
CI_{95\%}=[Q_{.025}(\hat\beta^*),Q_{.975}(\hat\beta^*)].
\]

Overall term p-values were obtained by dropping the complete term and using an F test, avoiding coefficient-by-coefficient tests for multi-parameter terms. The output contains 66 term/model rows. Among the 30 rows with comparable saved nominal and bootstrap p-values, 15 nominal p-values and one bootstrap p-value were below .05. This analysis addressed stability under repeated sampling rather than replacing the primary full-sample model.

## 5. Field chemistry versus NMR validation

Pearson correlations quantified agreement between conventional field values and corresponding NMR subclass measures. For paired observations ((x_i,y_i)),

\[
r=\frac{\sum_i(x_i-\bar x)(y_i-\bar y)}
{\sqrt{\sum_i(x_i-\bar x)^2\sum_i(y_i-\bar y)^2}}.
\]

The saved combined table contains 24 comparisons with N = 322–350; all 24 had nominal and adjusted p < .05. The nine manuscript correlations compare field HDL, LDL, or triglyceride values with small, medium, and large NMR subclasses. Linear regression lines and confidence bands visualize the conditional mean relationship, while r provides a unitless measure of linear association. These correlations validate convergent measurement behavior but do not establish interchangeability; that would require agreement analyses such as Bland-Altman methods.

## 6. Lipoprotein subclass abundance

Particle-number composition was summarized within HDL, LDL, and VLDL families for the whole population and by lifestyle. For subclass (s) within family (f), the displayed percentage was

\[
100\times\frac{\text{particle number}_{sf}}{\sum_{s'\in f}\text{particle number}_{s'f}}.
\]

The tables contain 84 HDL, 63 LDL, and 126 VLDL summary rows across particles and lifestyle strata. Donut charts are descriptive decompositions, not inferential tests. They are important because absolute concentrations can obscure how the particle pool is distributed among subclasses.

## 7. Fatty-acid profile analysis

Eight fatty-acid outcomes were modeled as functions of lifestyle, age, and sex. Complete-case N was 412 for DHA and LA, 413 for omega-3, 414 for SFA, 415 for unsaturation, 416 for omega-6, 417 for MUFA, and 420 for PUFA. The adjusted Urban-minus-Rural coefficients were estimated in the same regression framework used by the retained source workflow. Four of eight nominal p-values were below .05. Examples include MUFA (beta = 0.493, p = 1.22e-6), DHA (beta = -0.341, p = 4.93e-4), and omega-3 (beta = -0.277, p = .00564). These models isolated the lifestyle contrast from linear age and sex composition differences and reported effect direction and magnitude rather than relying only on unadjusted distributions.

## 8. Physical activity and water collection

Water-related activity scores from 3,323 participant rows were compared between Rural and Urban participants using the two-sided Wilcoxon rank-sum test with continuity correction. The statistic was W = 1,658,616 and p = 5.58e-30. The Wilcoxon test evaluates whether one group tends to have larger ranks than the other without requiring normally distributed scores. Its large-sample statistic is based on the sum of ranks, making it robust to skewed activity distributions, although it should not automatically be interpreted as a median test when group distribution shapes differ.

## 9. Lipoprotein composition: log ratios, CLR, PERMANOVA, and dispersion

### Why compositional methods were necessary

TG, phospholipids (PL), cholesterol esters (CE), and free cholesterol (FC) are parts of a constrained whole. Ordinary analysis of raw proportions can create spurious negative associations because increasing one part necessarily decreases at least one other part. For a D-part composition (x=(x_1,\ldots,x_D)), the centered log-ratio transformation was

\[
\operatorname{clr}(x_j)=\log\left(\frac{x_j}{g(x)}\right),\qquad
g(x)=\left(\prod_{k=1}^{D}x_k\right)^{1/D}.
\]

The pairwise heatmaps also used component-versus-rest log ratios and all pairwise subclass contrasts. PL, FC, CE, and TG each contributed 91 contrasts: 87, 80, 83, and 75 respectively had nominal p < .05 in the saved tables.

### Multivariate tests

Euclidean distances in CLR space are Aitchison distances. PERMANOVA partitioned the distance variation among predictors and assessed the lifestyle term by permutation. Within each of 14 subclasses, the adjusted model was

\[
\mathbf{CLR}_i\sim \text{Lifestyle}_i+ns(\text{Age}_i,3)+\text{Sex}_i.
\]

Model-specific N ranged from 356 to 415. All 14 lifestyle tests were nominally significant and remained significant after BH correction. The BH rule orders p-values (p_{(1)}\le\cdots\le p_{(m)}) and finds the largest k satisfying (p_{(k)}\le kq/m), controlling the expected false-discovery proportion under its assumptions.

PERMANOVA can respond to differences in within-group dispersion as well as centroid location, so `betadisper` diagnostics were retained. This is essential: a significant lifestyle PERMANOVA is interpreted primarily as a compositional-location difference only when dispersion does not provide a competing explanation.

## 10. Relative cargo enrichment regressions

This was a relative-cargo analysis, not a category over-representation test. Within each of 14 subclasses, the four cargo parts TG, PL, CE, and FC were zero-replaced if needed and CLR transformed. Each of the 56 subclass-by-cargo combinations was modeled as

\[
CLR_{cargo,i}=\beta_0+\beta_1I(\text{Urban}_i)+
\sum_{k=1}^3\gamma_kB_k(\text{Age}_i)+\delta I(\text{Male}_i)+\varepsilon_i,
\]

with Rural reference and HC3 uncertainty. There were no zero replacements in the realized analysis. N ranged from 356 to 415 (Rural n = 121–136; Urban n = 222–286). BH correction was applied once across all 56 tests; 43 were significant both nominally and at FDR < .05. A positive beta means that cargo is relatively enriched in Urban participants compared with the geometric mean of the four-part composition; it is not an absolute concentration difference.

## 11. Particle-number lifestyle forest extraction

The particle-number forest plot did not fit a new model. It extracted the 14 subclass particle-number outcomes from the authoritative 123-outcome lifestyle scan, preserving the original coefficients, HC3 confidence intervals, and Bonferroni decisions. These 14 rows had N = 374–425 (Rural n = 120–135; Urban n = 239–292), and six passed the original full-family Bonferroni threshold. This reuse was statistically important: applying a second correction only within the selected 14 outcomes would have changed the inferential family after seeing the results and could have overstated evidence.

## 12. Marker-correlation heatmaps

Pairwise correlations connected NMR lipoprotein traits to inflammation, diet, and activity markers. The saved tables contain 290 HDL correlations (N = 134–802; 226 p < .05), 220 LDL correlations (N = 133–670; 197 p < .05), and 350 VLDL correlations (N = 125–430; 314 p < .05). Correlation heatmaps efficiently screen direction and magnitude across a large cross-domain matrix, but correlated tests and shared participants mean the cells are not independent. They are best interpreted as a structured association map rather than separate causal claims.

## 13. Inflammation analyses

Four inflammation markers were first compared by lifestyle using

\[
Marker_i=\beta_0+\beta_1Lifestyle_i+\beta_2Age_i+\beta_3Sex_i+\varepsilon_i.
\]

N ranged from 400 to 827; two of four associations remained significant after FDR correction. Marker-specific descriptive summaries used N = 140–581 per lifestyle-marker cell.

Inflammation-to-metabolite models then regressed each standardized metabolite on marker value, lifestyle, age, sex, and a Lifestyle-by-Sex term:

\[
Z_{metabolite}=\beta_0+\beta_1Marker+\beta_2Lifestyle+
\beta_3Age+\beta_4Sex+\beta_5(Lifestyle\times Sex)+\varepsilon.
\]

The 716 saved associations had N = 48–807; 352 had nominal p < .05 and 297 remained significant after marker-wise FDR correction. Twelve significant negative and 285 significant positive associations were tabulated. Covariate adjustment reduced demographic and lifestyle confounding, while the interaction allowed sex-specific lifestyle structure; residual confounding remains possible.

## 14. Framingham and composite cardiovascular risk

Framingham 10-year risk was analyzed in 2,376 complete participant records with linear regression:

\[
Risk_i=\beta_0+\beta_1Urban_i+\beta_2Age_i+\beta_3Male_i+\varepsilon_i.
\]

The adjusted Urban coefficient was 0.626 (95% CI 0.211–1.042; p = .00315). Age and sex were included because they are strong determinants of calculated cardiovascular risk and differ potentially by lifestyle.

The bounded composite score used the same 2,376 complete records in a quasibinomial logit model,

\[
\log\frac{\mu_i}{1-\mu_i}=\beta_0+\beta_1Urban_i+\beta_2Age_i+\beta_3Male_i,
\]

which permits variance (phi\mu_i(1-\mu_i)) and therefore accommodates overdispersion relative to an ordinary binomial model. The Urban log-odds coefficient was 0.195 (95% CI 0.145–0.244; p = 1.44e-14). Estimated marginal means translated adjusted models back to interpretable group-level predictions.

## 15. Metabolite associations with cardiovascular risk

Each NMR metabolite was standardized and entered separately into age-, sex-, and lifestyle-adjusted models. Framingham risk used a Gaussian model; the composite outcome used a quasibinomial logit model. Thus, for metabolite j,

\[
g\{E(Y_i)\}=\beta_{0j}+\beta_{1j}Z_{ij}+\beta_{2j}Age_i+
\beta_{3j}Sex_i+\beta_{4j}Lifestyle_i,
\]

where (g(\mu)=\mu) or (log\{\mu/(1-\mu)\}). The coefficient reports the adjusted change per one-SD higher metabolite. Across 524 estimates, N ranged from 256 to 410; 183 nominal p-values and 102 outcome-specific FDR values were below .05. Separate FDR control by outcome respected the two distinct scientific families.

## 16. Mediation: marker to metabolite

The forward mediation analysis decomposed the association of lifestyle exposure with a metabolite outcome through a candidate circulating mediator. In the standard linear formulation,

\[
M_i=\alpha_0+aX_i+\boldsymbol\alpha_C'C_i+e_{Mi},
\]
\[
Y_i=\beta_0+c'X_i+bM_i+\boldsymbol\beta_C'C_i+e_{Yi}.
\]

The indirect effect is (ACME=ab), the direct effect is (ADE=c'), the total effect is (c=c'+ab), and the proportion mediated is (ab/c) when that ratio is stable and meaningful. The complete QC table contained 2,542 combinations, of which 562 had ACME FDR < .05. The QC-filtered bubble input retained 236 estimates with N = 166–412 (Rural n = 26–134; Urban n = 140–283); 37 additional statistically significant hits were explicitly recorded as dropped by QC rather than silently discarded.

FDR correction addressed the large mediation test family. The figure maps ACME sign and magnitude and statistical evidence. GlycA is retained as a mediator column even when it has no significant plotted hits, preserving the prespecified mediator universe. Mediation is scientifically important because it distinguishes a possible pathway from a total association, but causal interpretation requires consistency, positivity, correct model specification, no unmeasured exposure-mediator, exposure-outcome, or mediator-outcome confounding, and no mediator-outcome confounder caused by exposure. Cross-sectional timing substantially limits causal claims.

## 17. Reverse-direction mediation: metabolite to inflammation

The reverse analysis tested the distinct pathway Lifestyle -> metabolite -> inflammation. The same ACME/ADE decomposition was applied with the metabolite as mediator and inflammation marker as outcome. The validated table contains 713 models with N = 98–807; 162 ACME FDR values were below .05. Keeping this direction separate is essential because reversing mediator and outcome changes the causal hypothesis and generally changes both coefficients and identifying assumptions. Results support statistical compatibility with an indirect pathway, not proof of temporal mediation.

## 18. Environmental linkage and heat validation

Participant sampling locations were reconciled with environmental and accelerometer records. The linkage table contained 3,826 participants, 181 accelerometer support rows, and 52 standardized-location summaries with location N = 1–308. Missing or unresolved location/coordinate records were saved rather than silently removed.

Pipeline heat estimates were validated against 2-m measurements in 947 paired records. Pearson r was .939 (95% CI .931–.946; t = 83.97, df = 945, p numerically < machine reporting precision), and Spearman rho was .935. Pearson correlation tests linear agreement in rank-preserving units, while Spearman correlation tests monotone concordance and is less sensitive to outliers. Their close agreement supports robust linkage, although correlation alone does not test absolute calibration.

## 19. External subclass comparisons

Published summary distributions were reproduced for four Hong Kong HDL subclasses and eight LDL patient/control subclass summaries. These are external descriptive benchmarks, not participant-level inferential models in the Turkana cohort. Their value is contextual: they show whether the observed subclass architecture is qualitatively consistent with prior populations while avoiding invalid pseudo-replication from literature-level summaries.

## 20. Global population meta-analysis

### Pairwise standardized mean differences

For each eligible population and each of HDL, LDL, and total cholesterol, the analysis compared the population mean with Framingham using pairwise Cohen's d. Groups required N > 30. With group 1 denoting the population and group 0 Framingham,

\[
s_p=\sqrt{\frac{(n_1-1)s_1^2+(n_0-1)s_0^2}{n_1+n_0-2}},\qquad
d=\frac{\bar x_1-\bar x_0}{s_p}.
\]

The approximate standard error was

\[
SE(d)=\sqrt{\frac{n_1+n_0}{n_1n_0}+\frac{d^2}{2(n_1+n_0-2)}},
\]

with (d\pm1.96SE(d)) confidence intervals. There were 785 population-trait results. Standardization made contrasts comparable despite different lipid SDs, while pairwise pooled SDs preserved the reference comparison intended by the source analysis.

### Population distributions

Complete population-level means were retained for 837 rows, with reported cohort N from 5 to 340,470. These plots are descriptive and show the empirical global range; they do not weight visual density by precision unless explicitly stated.

### Population clustering

Population records were pooled by study/ancestry using participant-N-weighted means, preserving population labels. Total cholesterol and the LDL/HDL ratio were standardized as

\[
z_{ij}=\frac{x_{ij}-\bar x_j}{s_j}.
\]

K-means with k = 3, seed 123, and 50 random starts minimized within-cluster sum of squares

\[
\sum_{k=1}^{3}\sum_{i\in C_k}\|z_i-\mu_k\|^2.
\]

There were 115 pooled population rows with source N = 12–340,470. Candidate k = 2–10 solutions were diagnosed using total within-cluster sum of squares and mean silhouette width. K-means is efficient and transparent for identifying broad lipid-profile groupings, but clusters are descriptive, scale-dependent partitions rather than biological ancestry categories.

### Latitude

Each lipid mean was min-max scaled,

\[
x^*=\frac{x-\min(x)}{\max(x)-\min(x)},
\]

filtered with the 1.5-IQR rule, and regressed on absolute latitude. HDL, LDL, and total cholesterol models used 356–726 population rows; all three latitude slopes had p < .05. Linear inference provided a simple global trend estimate, while loess curves were visualization only. Ecological inference is limited because population-level associations need not hold within individuals.

### Region and biome

Region and biome were new methodological additions because the archived source cleaned these fields but did not analyze them. Participant-N-weighted descriptive means and weighted linear models were fitted, requiring at least two population rows per group. Region produced 45 coefficient rows using 346–722 population rows per trait/model family, with 30 p < .05. Biome produced 37 coefficient rows using 320–700 rows, with 10 p < .05. Weighting by N gives larger cohorts more influence, improving efficiency when means from larger samples are more stable, but it is not equivalent to inverse-variance meta-analysis when within-study SEs are unavailable.

### Cross-cohort heritability

The heritability table contains 126 cohort-trait-scenario rows with cohort N = 296–30,000. Three explicit Turkana scenarios were retained because the archived analysis overwrote this object multiple times; the 2026 repeat was identified as the effective final historical object, not asserted to be scientifically superior. For phenotype variance (V_P) and additive genetic variance (V_A), narrow-sense heritability is

\[
h^2=\frac{V_A}{V_P}.
\]

Reported uncertainty was retained from the source estimates. Cross-cohort comparison asks whether the fraction of phenotypic variance attributable to measured additive genetic differences changes across environments and cohorts; it does not imply that a trait is immutable or that between-population differences are genetic.

### Literature-curation workflow

The retained workflow reports more than one million publications identified, more than 2,000 records screened, approximately 960 studies entered, approximately 900 used to visualize distributions, and approximately 360 with mean, SD, and N used for Cohen's d. These are provenance claims embedded in the archived script and are not derivable from the supplied meta-analysis CSV; they should be reported with their original qualifiers.

## 21. Visualization-only downstream stages

The volcano-trait boxplot module stratified the already analyzed traits into HDL, IDL, LDL, VLDL, and other display families. It did not create a new inferential test and therefore should inherit the coefficients and corrected significance decisions of the authoritative lifestyle scan. Likewise, the subclass particle-number forest was an extraction, and the four combined manuscript figures were constructed natively from saved tables and plotting data without refitting statistical models. This separation prevents a visual subset from silently becoming a new hypothesis family and guarantees that plotted estimates, confidence intervals, p-values, and annotations remain identical to the saved analyses.

## 22. Why the overall strategy was valid, important, and efficient

The analysis architecture matched methods to data geometry. Standard regressions addressed adjusted mean differences; splines handled nonlinear age confounding parsimoniously; HC3 protected inference against heteroskedasticity; interactions tested effect modification directly; bootstrap distributions evaluated sampling stability; Wilcoxon tests handled skewed scores; CLR/Aitchison methods respected compositional constraints; PERMANOVA tested multivariate composition; dispersion tests guarded its interpretation; quasibinomial models handled bounded overdispersed risk; mediation decomposed total associations into direct and indirect components; and standardized mean differences enabled cross-population comparison.

Multiplicity was treated at the family level rather than ignored. Bonferroni was used for the principal 123-trait confirmatory scan, while BH FDR was used for larger exploratory families where controlling the expected false-discovery proportion offered better power. Exact model-specific complete-case N, confidence intervals, and corrected p-values were saved, making the analysis auditable.

The pipeline was computationally efficient because preprocessing was performed once, reusable RDS objects were saved, independent modules could be run separately, plotting stages read saved results rather than refitting models, and manifests recorded outputs and provenance. Efficiency did not come from replacing the statistical estimand with an approximation: the native figure builder never reran analyses, and the bootstrap retained 10,000 stratified resamples.

## 23. Interpretation boundaries

The strongest justified wording is “associated with,” “differed between,” “statistically compatible with an indirect pathway,” or “explained variation in.” Cross-sectional participant-level models do not by themselves establish temporal order or causality. Population-level meta-analysis is ecological. Correlation is not agreement. A nonsignificant result is not proof of no effect, especially in rare-genotype and small complete-case strata. Statistical significance should be interpreted alongside effect magnitude, confidence intervals, outcome scale, multiplicity family, biological plausibility, and data quality.

These limitations do not negate the work. They define the precise scope in which the analyses are informative: a reproducible, covariate-adjusted, multiplicity-aware characterization of lifestyle, lipid, inflammatory, genetic, environmental, cardiovascular-risk, mediation, and global population patterns.
