
# Restoring the Vaginal Microbiome to Prevent HIV and Preterm Birth: A Population-Level Modeling Study in South Africa

**Jamie A. Cohen1,***, **Lillian Dillard1**, **Haina Shin2**, **Jennifer Gardiner2**, **Cecile Vernochet3**, **Sharon Achilles2**

1 *Institute for Disease Modeling, Gates Foundation, Seattle, WA, USA*
2 *Reproductive Health Technologies, Gates Foundation, Seattle, WA, USA*
3 *Gates Medical Research Institute, Cambridge, MA, USA*

* Corresponding author: jamie.cohen@gatesfoundation.org

---

## ABSTRACT

### Background

Bacterial vaginosis (BV) is highly prevalent in sub-Saharan Africa and is associated with increased risk of both HIV acquisition and adverse pregnancy outcomes, including preterm birth (PTB). Standard antibiotic treatment provides only transient benefit, with high recurrence rates. Live biotherapeutic products (LBPs), designed to restore and maintain protective Lactobacillus-dominant vaginal microbiota, represent a promising novel intervention, but their potential population-level impact remains uncertain.

### Methods

We developed a stochastic, agent-based model simulating vaginal microbiome dynamics, HIV transmission, and pregnancy outcomes among women in South Africa from 1990 to 2050. The model captured recurrent microbiome transitions, differential treatment response, sexual behavior, HIV natural history, and pregnancy-specific risks. We evaluated hypothetical LBP deployment beginning in 2033 across a range of product characteristics, including biological efficacy (50–80%), duration of protection (6–18 months), and microbiome stability, and delivery strategies integrated into existing symptomatic and prenatal care pathways. Primary outcomes were cumulative HIV infections and preterm births averted between 2033 and 2050.

### Findings

Introduction of LBP in 2033 was projected to avert between 54 000 and 465 000 HIV infections (1·7–14·9% reduction) and 353 000 to 477 000 preterm births (13·7–18·5% reduction) by 2050, depending on product characteristics. Meaningful HIV prevention (>5% reduction) required biological efficacy of at least 65% combined with protection lasting 12 months or longer, whereas PTB reduction was less sensitive to duration and achievable with shorter-acting products when delivered through prenatal care. Sensitivity analyses identified long-term microbiome stability, effectiveness in women with refractory dysbiosis, and timing of implementation as key drivers of impact.

### Interpretation

Live biotherapeutic products targeting vaginal dysbiosis could substantially reduce both HIV transmission and preterm birth in high-burden settings. Product development should prioritize durable colonization and sustained microbiome stability to achieve meaningful HIV prevention, while even shorter-acting formulations may provide significant benefits for maternal and neonatal health. Integrating vaginal microbiome interventions into existing sexual and reproductive health services could represent an important addition to combination HIV prevention and maternal health strategies.

### Funding

[To be completed]

**Keywords:** vaginal microbiome, bacterial vaginosis, live biotherapeutic products, HIV prevention, preterm birth, agent-based modeling, South Africa

---

## RESEARCH IN CONTEXT

### Evidence before this study

We searched PubMed and Web of Science up to December 2024 using combinations of the terms "bacterial vaginosis", "vaginal microbiome", "HIV", "preterm birth", "Lactobacillus crispatus", and "live biotherapeutic products". Observational studies and meta-analyses consistently demonstrate that BV is associated with increased risk of HIV acquisition and transmission and with adverse pregnancy outcomes, including preterm birth. Antibiotic treatment of BV is limited by high recurrence rates, and recent clinical trials suggest that live biotherapeutic products may reduce BV recurrence by restoring protective Lactobacillus-dominant microbiota. However, no prior studies have evaluated the population-level impact of vaginal microbiome interventions on HIV and pregnancy outcomes, nor identified minimum product characteristics required for public health benefit.

### Added value of this study

To our knowledge, this is the first population-level modeling study to integrate vaginal microbiome dynamics, HIV transmission, and pregnancy outcomes within a single simulation framework. By explicitly modeling recurrent dysbiosis, differential treatment response, and realistic care-seeking pathways, we quantify the potential dual impact of LBPs on HIV and preterm birth and identify critical thresholds for efficacy, duration of protection, and microbiome stability. The analysis provides concrete quantitative targets to inform LBP product development and trial design.

### Implications of all available evidence

Vaginal dysbiosis represents a modifiable biological risk factor with implications for both HIV prevention and maternal and neonatal health. Live biotherapeutic products capable of achieving durable microbiome restoration could meaningfully reduce HIV transmission in high-burden settings, while even shorter-acting products may substantially reduce preterm birth when delivered through prenatal care. These findings support further clinical development of LBPs and their evaluation as part of integrated sexual, reproductive, and maternal health programmes in low- and middle-income countries.

---

## INTRODUCTION

### The Burden of Bacterial Vaginosis in Sub-Saharan Africa

Bacterial vaginosis (BV) is the most common cause of vaginal symptoms among women of reproductive age worldwide, with disproportionately high prevalence in sub-Saharan Africa, where estimates range from 30-50% (1,2). Unlike other common reproductive tract infections, BV is characterized by a dysbiotic shift in the vaginal microbiome from a protective Lactobacillus-dominant community state to one dominated by diverse anaerobic bacteria (3,4). This dysbiosis is not merely a nuisance condition: it represents a chronic, recurrent state associated with profound reproductive and infectious disease consequences. Current antibiotic treatment with metronidazole or clindamycin offers only temporary relief, with recurrence rates exceeding 50% within 6-12 months, largely due to persistence of biofilm-associated bacteria (5,6). The high prevalence, recurrent nature, and treatment failures of BV create a persistent reservoir of dysbiosis at the population level with far-reaching public health implications.

### Bacterial Vaginosis as a Driver of HIV Transmission and Acquisition

The relationship between BV and HIV is one of the most consistently observed biological cofactors for HIV acquisition. Women with BV face a 1.5-3-fold increased risk of both acquiring and transmitting HIV (7,8), mediated through multiple biological mechanisms including disruption of the epithelial barrier, depletion of antimicrobial peptides, recruitment of HIV target cells, and chronic genital inflammation (9,10). In high HIV prevalence settings such as South Africa—where HIV prevalence among women of reproductive age exceeds 20%—this elevated susceptibility translates into substantial population-level impacts. The combination of high BV prevalence (30-50%) and elevated HIV susceptibility suggests that BV may account for a substantial proportion of HIV infections at the population level. Despite this evidence, BV remains largely absent from HIV prevention strategies, which have focused primarily on biomedical interventions such as pre-exposure prophylaxis (PrEP) and behavioral interventions. The failure to address vaginal dysbiosis represents a critical gap in combination HIV prevention efforts.

### Bacterial Vaginosis and Adverse Pregnancy Outcomes

Beyond its role in HIV transmission, BV poses significant risks during pregnancy, with well-established associations with preterm birth, low birth weight, and other adverse neonatal outcomes (11,11). The biological mechanisms linking BV to preterm birth include ascending infection, production of prostaglandins and other inflammatory mediators that trigger early labor, and weakening of fetal membranes (11). Meta-analyses consistently demonstrate a 1.5-2-fold increased risk of preterm birth among women with BV (11,11), with even stronger associations observed in high-risk populations. Preterm birth remains the leading cause of neonatal mortality worldwide and a major contributor to infant morbidity and long-term developmental challenges (11). In South Africa, where preterm birth rates approach 15% (11), and BV prevalence in pregnancy exceeds 30% (11), the population attributable fraction of PTB due to BV may be substantial. Current prenatal screening and treatment guidelines for BV vary widely and show inconsistent effectiveness, in part due to high recurrence rates following antibiotic treatment (11). Novel interventions that provide more durable protection against vaginal dysbiosis during pregnancy could therefore yield significant reductions in preterm birth and associated sequelae.

### Live Biotherapeutic Products as a Novel Intervention

Live biotherapeutic products (LBP) represent a paradigm shift in BV management, moving from antibiotics that temporarily suppress pathogenic bacteria to biologics that actively restore and maintain a protective Lactobacillus-dominant vaginal microbiome. Unlike consumer probiotics, LBPs are regulated biologic products under FDA oversight (11,11) designed for strain-specific engraftment and durable ecological change through targeted delivery of Lactobacillus crispatus strains selected or engineered for stable engraftment in the vaginal environment and sustained protection against dysbiosis. The rationale for LBP stems from decades of research demonstrating that Lactobacillus crispatus (community state type I) and to a lesser extent L. iners-dominated communities (CST III) provide natural protection against BV through lactic acid production, competitive exclusion of pathogens, production of antimicrobial compounds, and maintenance of an acidic vaginal pH (11,11). Early clinical trials of LBP formulations have shown promising results for both BV treatment and recurrence prevention (11,11), with several products now in late-stage development. LBP offers potential advantages over antibiotics, including: (1) longer duration of effect through sustained colonization; (2) favorable safety profile suitable for use in pregnancy; (3) restoration of natural protective mechanisms rather than mere pathogen suppression; and (4) potential for self-administration and acceptability advantages. However, critical knowledge gaps remain regarding the population-level impact of LBP deployment, the minimum product characteristics (efficacy, duration of protection) necessary for meaningful public health benefits, and optimal delivery strategies to maximize impact on HIV and preterm birth.

### Study Objectives and Methodological Innovation

Mathematical modeling provides a powerful tool for addressing these knowledge gaps prior to large-scale implementation, enabling exploration of product characteristics and delivery strategies across ranges that may not be feasible in clinical trials. To date, however, modeling of vaginal microbiome interventions has been limited by the lack of frameworks that adequately capture the dynamic, recurrent nature of vaginal dysbiosis, its interactions with other infectious diseases, and the complexity of implementation through existing health system touchpoints. We developed a novel agent-based model that, to our knowledge, represents the first integration of vaginal microbiome dynamics, HIV transmission, and pregnancy outcomes in a single population-level simulation framework. This approach enables us to capture key features essential for realistic impact estimation, including: individual heterogeneity in microbiome trajectories and treatment response; temporal dynamics of colonization, clearance, and recurrence; interactions between BV, pregnancy, and HIV at the individual and population levels; and realistic care-seeking and treatment pathways through symptomatic and prenatal care.

**Rationale for South Africa as Primary Case Study:** We focus on South Africa for two key reasons. First, a consortium of LBP products is currently undergoing clinical testing in South Africa, providing an opportunity to validate model predictions against emerging trial data and refine projections as evidence accumulates. Second, South Africa's combination of high HIV prevalence (~20% among women of reproductive age), high BV prevalence (30-50%), and substantial preterm birth burden (~15%) creates conditions where LBP impact potential is greatest. The convergence of these epidemics makes South Africa a priority setting for LBP deployment and an important test case for understanding population-level benefits in high-burden contexts.

The objectives of this study were to: (1) estimate the population-level impact of LBP on HIV infections and preterm births in South Africa under varying product characteristics and delivery strategies; (2) identify critical thresholds for LBP efficacy and duration of protection necessary to achieve meaningful public health impact; (3) determine optimal delivery strategies, including the relative value of treatment through symptomatic care vs. prenatal screening pathways; and (4) assess the robustness of impact estimates to uncertainty in key parameters including stability of microbiome changes, treatment response in women with refractory dysbiosis, and intervention timing. Our findings aim to inform product development priorities, clinical trial design, and implementation planning for this promising new class of reproductive health interventions.

---

## METHODS

### Study design

We developed a stochastic agent-based model to simulate vaginal microbiome dynamics, HIV transmission, and pregnancy outcomes in South Africa from 1990 to 2050. The model followed 100 000 male and female agents through sexual partnerships, care-seeking, treatment, and health outcomes. We compared a baseline scenario without live biotherapeutic products (LBPs) to intervention scenarios in which LBP was introduced in 2033, varying product characteristics and delivery strategies. Primary outcomes were evaluated from 2033 to 2050. The model was implemented using Starsim, an open-source agent-based modeling framework (11). Detailed model equations, parameter values, calibration procedures, and extended sensitivity analyses are provided in Supplementary Appendix 2.

### Model overview

The model integrated three interacting components: vaginal microbiome dynamics, HIV transmission, and pregnancy outcomes. Female agents were assigned an underlying microbiome predisposition at sexual debut and could experience recurrent transitions between microbiome states over time, influenced by sexual behaviour, partner characteristics, and treatment. The vaginal microbiome was represented using three clinically relevant community state types (CSTs): CST I (Lactobacillus crispatus–dominant), CST III (L iners–dominant), and CST IV (diverse anaerobes, bacterial vaginosis). HIV transmission occurred through sexual and vertical routes, with dysbiotic microbiome states conferring increased HIV acquisition and transmission risk based on meta-analytic estimates (7,8). Pregnancy was modeled explicitly, with BV during pregnancy associated with increased risk of preterm birth (11,11). Standard-of-care metronidazole treatment was delivered through symptomatic care and prenatal screening pathways, with response varying by underlying microbiome predisposition. Impact estimates represent potential benefits contingent on achieving sustained microbiome restoration rather than complete elimination of BV-associated risk.

### Vaginal microbiome representation

At sexual debut, women were assigned a durable microbiome predisposition (15% CST I, 85% non–CST I), reflecting distributions observed in longitudinal cohort studies (11,11). Women experienced stochastic transitions toward more dysbiotic states, with rates calibrated to reproduce observed BV prevalence (30–50% in South African cohorts) and high recurrence following antibiotic treatment (1,2,5,6). Transition risks were modified by sexual activity and partner circumcision status. Natural clearance of dysbiosis occurred over weeks to months, reflecting the heterogeneous natural history observed in untreated women (11,11). Full transition structures and calibration targets are described in Supplementary Appendix 2.

### LBP intervention scenarios

We evaluated hypothetical LBP products introduced in 2033 and delivered through existing care pathways. Three product characteristics were varied to capture uncertainty in LBP performance.

**Efficacy** was defined as the probability that LBP treatment resulted in durable restoration of a protective CST I microbiome rather than transient colonization. Given limited clinical efficacy data, we evaluated plausible efficacy levels of 50%, 65%, and 80%, informed by early-phase trials (11,11). In baseline scenarios, LBP was assumed to be effective only among women who responded to initial metronidazole treatment; sensitivity analyses explored effectiveness in women with refractory dysbiosis.

**Duration of protection** represented the persistence of LBP-induced colonization before reversion risk increased. We evaluated short (6 months), medium (12 months), and long (18 months) protection durations. Women maintaining protective colonization beyond 12 months were assumed to achieve durable microbiome shifts, reflecting evidence that sustained colonization may allow restructuring of the vaginal ecosystem (11,11).

**Microbiome stability** captured geographic differences in the durability of Lactobacillus dominance. In baseline scenarios, LBP-treated women experienced substantially reduced transition rates back to dysbiosis; sensitivity analyses explored scenarios with limited or no improvement in stability.

### Delivery pathways

LBP was delivered primarily as adjunctive therapy following metronidazole treatment, integrating into existing symptomatic and prenatal care pathways and achieving population coverage of approximately 45% without additional screening infrastructure. In sensitivity analyses, we evaluated expanded delivery to pregnant women with intermediate vaginal dysbiosis (Nugent scores 4–6) who do not receive antibiotics under standard care but may benefit from prophylaxis against preterm birth (11,11). Uptake of LBP was assumed to be 90% when offered.

### Outcomes and analysis

Primary outcomes were cumulative HIV infections and preterm births averted between 2033 and 2050, calculated as differences between intervention and no-intervention scenarios. Number needed to treat (NNT) was calculated as the total number of LBP treatment courses delivered divided by outcomes averted.

We evaluated nine core intervention scenarios representing all combinations of three efficacy levels and three protection durations. Five sensitivity analyses examined robustness to key uncertainties using a reference product profile (80% efficacy, 12-month duration): long-term microbiome stability, effectiveness in refractory dysbiosis, timing of LBP introduction, expanded prenatal delivery, and improved metronidazole efficacy.

### Calibration and uncertainty

The model was calibrated to reproduce South African HIV prevalence trends from 1990 to 2020 and BV prevalence and recurrence patterns observed in South African cohorts. All scenarios were run using ten random seeds to capture stochastic uncertainty. Results are reported as medians with 5th–95th percentile ranges.

### Role of the funding source

[To be completed]

### Ethics

This modeling study used publicly available, aggregate data and did not involve human participants. Ethical approval was not required.

---

## RESULTS

### Model calibration

The model reproduced observed South African HIV prevalence trends from 1990 to 2020, matching the epidemic rise through the 1990s, peak prevalence around 2005-2010 at approximately 20% among women aged 15-49, and subsequent decline following antiretroviral therapy (ART) scale-up. The vaginal microbiome module produced BV prevalence of 60% and recurrence rates of approximately 50% within 12 months following metronidazole treatment, consistent with observational data from South African cohorts.

### Overall population-level impact

#### Impact Across Efficacy and Duration Combinations

Figures 1 and 2 present the population-level impact of LBP across all combinations of efficacy (50%, 65%, 80%) and duration (6, 12, 18 months) over the period 2033-2050. Both HIV infections and preterm births averted increased monotonically with both higher efficacy and longer duration, demonstrating clear dose-response relationships.

**HIV Infections Averted:** In the no-LBP baseline scenario, 3,113,829 (95% UI: 3,015,896-3,184,585) HIV infections occurred over 2033-2050. LBP introduction prevented between 53,581 and 465,118 HIV infections depending on product characteristics. The lowest-impact scenario (50% efficacy, 6-month duration) averted 53,581 (95% UI: -18,109 to 154,640) HIV infections, representing a 1.7% (95% UI: -0.6% to 5.0%) reduction—a modest impact with uncertainty spanning the null. In contrast, the highest-impact scenario (80% efficacy, 18-month duration) averted 465,118 (95% UI: 381,201-605,489) HIV infections, representing a 14.9% (95% UI: 12.6%-17.2%) reduction. The middle scenario (65% efficacy, 12-month duration) averted 253,645 (95% UI: 179,073-338,729) infections, an 8.2% (95% UI: 5.8%-10.8%) reduction.

**Preterm Births Averted:** In the baseline scenario, 2,577,812 (95% UI: 2,494,425-2,654,069) preterm births occurred over 2033-2050. LBP prevented between 353,270 and 477,342 PTBs across scenarios. PTB impact was less sensitive to duration than HIV impact. Even the lowest-impact scenario (50% efficacy, 6-month duration) averted 353,270 (95% UI: 290,044-405,574) PTBs, a 13.7% (95% UI: 11.3%-16.5%) reduction. The highest-impact scenario (80% efficacy, 18-month duration) averted 477,342 (95% UI: 425,433-519,638) PTBs, an 18.5% (95% UI: 16.0%-21.1%) reduction.

For HIV prevention, meaningful population-level impact (>5% reduction) required either efficacy ≥65% with duration ≥12 months, or efficacy of 80% with duration ≥6 months. For PTB prevention, the threshold was lower: efficacy ≥50% achieved >10% reduction regardless of duration.

Impact accumulated gradually over the 17-year evaluation period. By 2040, the best-case scenario had averted approximately 150,000 HIV infections and 180,000 PTBs; by 2050, cumulative impacts reached 465,000 HIV infections and 477,000 PTBs averted. HIV incidence in LBP scenarios declined steadily from 2033 onward, with the rate of decline proportional to product efficacy and duration (Supplemental Figure S2). PTB incidence showed similar declining trends, with reductions evident within the first year of LBP introduction (Supplemental Figure S3).

### Key drivers of impact

#### Number Needed to Treat

Number needed to treat (NNT) for HIV prevention ranged from 104 (95% UI: 97-111) for the best-case scenario (80% efficacy, 18-month duration) to 1,305 (95% UI: 1,055-1,835) for the worst-case scenario (50% efficacy, 6-month duration), a 12.5-fold difference. For PTB prevention, NNT ranged from 99 (95% UI: 95-103) at best case to 216 (95% UI: 194-250) at worst case, a 2.2-fold difference (Figure 3).

Duration was a critical driver of HIV impact but not PTB impact. Increasing duration from 6 to 18 months multiplied HIV infections averted by approximately 5-fold at 50% efficacy and 3.6-fold at 80% efficacy. In contrast, PTB impact varied only modestly with duration (13.7% to 13.8% reduction at 50% efficacy across duration levels). At 80% efficacy, extending duration from 6 to 18 months reduced HIV NNT by 7.5-fold (from 783 to 104), while PTB NNT dropped only 1.6-fold (from 154 to 99).

### Sensitivity analyses

Sensitivity analyses used a reference product profile (80% efficacy, 12-month duration) with individual parameters varied one at a time.

#### Stability After Clearance

Stability of microbiome changes following LBP substantially modified impact estimates. In the baseline reference scenario, we assumed 10% stability (LBP-treated women experience 10% of baseline transition rates back to dysbiosis). Under 100% stability assumptions (no improvement), 100% stability yielded 356,000 HIV infections averted versus 302,000 under 10% stability—an additional 54,000 infections averted. PTB impact was less sensitive to stability assumptions (Figure 4).

#### LBP Impact in Refractory Dysbiosis

LBP efficacy in women with refractory dysbiosis (CST IV non-responders to metronidazole) was varied from baseline 0% to 25%, 50%, or 100%. At the reference product profile, achieving 100% response in CST IV women increased HIV infections averted from 302,000 to 428,000 (additional 126,000) and PTBs averted from 474,000 to 586,000 (additional 112,000). Even modest CST IV efficacy (25%) yielded 58,000 additional HIV infections and 51,000 additional PTBs averted. Figure 5 presents consolidated NNT across these sensitivity scenarios.

#### Introduction Timing

Delaying LBP introduction from 2033 to 2040 reduced cumulative impact proportionally to the shortened evaluation period. For the best-case scenario (80% efficacy, 18-month duration), introduction in 2040 versus 2033 reduced HIV infections averted from 465,000 to 287,000 (38% reduction) and PTB from 477,000 to 295,000.

#### Prenatal Intermediate Treatment

Expanding LBP eligibility to pregnant women with intermediate Nugent scores (4-6) yielded modest incremental impact. For the reference scenario, adding prenatal intermediate treatment increased HIV infections averted from 302,000 to 318,000 (+16,000) and PTBs averted from 474,000 to 503,000 (+29,000).

#### Improved Metronidazole

Improving metronidazole efficacy in CST III women from 82% to 92% yielded modest reductions in LBP impact, indicating partial substitution. For the reference LBP scenario, improved MTZ reduced HIV infections averted by LBP from 302,000 to 276,000 (-8.6%) and PTBs averted from 474,000 to 448,000 (-5.5%). However, the combination of improved MTZ + LBP yielded greater impact than either alone. With both interventions, total HIV infections were reduced by 11.2% (versus 9.7% with LBP alone using standard MTZ, or 2.8% with improved MTZ alone). LBP scenarios produced greater long-term reductions than improved MTZ scenarios.

### Stratified impacts

Impact was concentrated among women aged 20-35 years (Supplemental Figure S1). Women aged 20-24 accounted for 32% of HIV infections averted; women aged 25-34 accounted for 48% of PTBs averted. Among HIV-negative women at baseline, LBP prevented primary HIV acquisition (87% of total HIV infections averted). Among HIV-positive women, LBP reduced onward transmission (13% of total infections averted).

---

## DISCUSSION

This modeling study explored the potential population-level impact of live biotherapeutic products (LBPs) for vaginal microbiome restoration in South Africa, a setting with high burdens of bacterial vaginosis, HIV, and preterm birth. Our results suggest that LBPs achieving efficacy ≥65% with protection lasting ≥12 months could avert 8-15% of HIV infections and 14-19% of preterm births over 2033-2050, depending on product characteristics and implementation strategies. The sensitivity analyses identified several key uncertainties—including long-term microbiome stability, efficacy in women with refractory dysbiosis, and timing of introduction—that substantially influence projected impact. These findings may inform product development priorities and implementation planning, while highlighting critical evidence gaps requiring resolution through clinical trials and post-marketing surveillance.

### Biological mechanisms and duration requirements

The differential sensitivity of HIV versus PTB outcomes to duration of protection reflects fundamental differences in the temporal relationship between dysbiosis and disease risk. For HIV prevention, the model projects that protection must persist across years of sexual activity to accumulate meaningful reductions in acquisition risk. This temporal requirement explains why HIV impact varied 5-fold between 6-month and 18-month products at constant efficacy, with duration emerging as the dominant driver of HIV prevention benefits.

In contrast, PTB prevention showed less sensitivity to duration because the relevant risk window is concentrated within pregnancy. The model suggests that even transient microbiome restoration during gestation could yield substantial PTB reductions if timed appropriately through prenatal care pathways. This biological distinction has implications for product development: interventions prioritizing PTB prevention may reasonably optimize for efficacy over duration, while dual-benefit products targeting both HIV and PTB outcomes would require sustained colonization persistence to realize HIV prevention potential.

The importance of stability following initial colonization success represents a critical uncertainty. Our sensitivity analyses revealed 40-60% variation in projected impact depending on assumptions about long-term microbiome maintenance after initial LBP-induced restoration. Current clinical data on stability beyond 6-12 months are limited. Post-marketing surveillance measuring recurrence rates at 18-24 months would be valuable for refining impact projections and understanding whether LBP induces permanent microbiome shifts or requires periodic retreatment.

### Comparison with existing interventions

Contextualizing LBP impact estimates relative to other prevention interventions requires cautious interpretation given differences in target populations, delivery strategies, and evidence maturity. For HIV prevention, oral PrEP demonstrates NNTs of approximately 13-40 depending on adherence and population risk (11,11), while our model suggests LBP NNTs of 104-1,305 depending on product characteristics. These ranges should not be directly compared as intervention rankings, as PrEP targets high-risk individuals through focused delivery while LBP in our model reaches a broader population through existing care pathways.

For PTB prevention, vaginal progesterone in women with short cervix demonstrates NNT of approximately 11 (11), while our population-level NNT estimates of 99-216 reflect delivery to a broader risk population including women without specific high-risk indicators. The dual benefit of LBP across both HIV and PTB endpoints may strengthen the value proposition, though formal cost-effectiveness analyses incorporating delivery costs, acceptability, and adherence are needed to inform resource allocation decisions.

Our model results suggest that BV may account for approximately 15% of HIV infections in this population, as evidenced by the magnitude of impact achievable through microbiome restoration. This estimate is consistent with calculations based on BV prevalence (30-50%) and the meta-analytic relative risk estimates for HIV acquisition (1.5-3-fold) (7,8). The modeling extends these static attributable fraction calculations by projecting how intervention characteristics and delivery strategies modify achievable impact. but the modeling extends these static estimates by projecting how intervention characteristics and delivery strategies modify achievable impact. The improved metronidazole sensitivity analysis suggests that interventions achieving sustained microbiome restoration could yield greater long-term impact than improvements in antibiotic durability alone, though both strategies merit continued investment given their complementary mechanisms.

### Implications for product development and implementation

The threshold analysis identified minimum product performance targets that may inform development priorities. The model suggests that efficacy ≥65% combined with duration ≥12 months could be necessary for meaningful HIV prevention impact, while PTB prevention appears achievable at lower performance thresholds. These benchmarks should be interpreted as exploratory projections subject to substantial uncertainty in underlying assumptions rather than definitive development targets.

The sensitivity analysis examining efficacy in women with refractory dysbiosis revealed substantial additional impact potential beyond the base scenarios. The model suggests that achieving even 25% efficacy in women who do not respond to metronidazole could avert considerable additional HIV infections and preterm births. This finding highlights a potentially high-value development target, though it requires validation through clinical studies characterizing LBP performance in severely dysbiotic women.

Clinical trials could prioritize measurement of long-term colonization persistence at 6, 12, and 18 months post-treatment, not only short-term Nugent score normalization at 4-8 weeks. Serial microbiome sampling to characterize colonization dynamics and identify early predictors of long-term persistence would enable more precise parameterization of impact models. Stratification of efficacy by baseline dysbiosis severity would similarly refine projections and identify populations most likely to benefit.

For implementation, the model explored delivery through existing BV treatment and prenatal care pathways, achieving 45% population coverage without requiring new screening infrastructure. This approach leverages existing care-seeking patterns and concentrates treatment during critical risk windows, though real-world uptake and adherence may differ substantially from model assumptions. Implementation pilots in high-burden settings would be valuable for quantifying actual coverage and identifying operational barriers before national scale-up.

### Limitations

Several important limitations should inform interpretation of these findings. First, model projections rely heavily on uncertain parameters including LBP efficacy, duration, and stability—parameters for which clinical data remain limited. Our ranges reflect plausible values based on early-phase trials but may not capture the actual performance of specific products in development. As Phase III trial data emerge, model parameters should be updated and projections refined.

Second, we assumed high uptake and adherence (90% when offered) without explicit representation of heterogeneity in acceptability, access barriers, or adherence to multi-dose regimens. Real-world uptake could vary substantially by age, education, HIV status, and other factors, potentially reducing population-level coverage below model estimates. Behavioral adaptation to LBP availability (e.g., reduced condom use) was not incorporated and could partially offset HIV prevention benefits. Similarly, we did not model potential resistance emergence or microbiome evolution in response to widespread LBP use.

Third, the model simplifies vaginal microbiome complexity into three community state types, collapsing substantial within-category heterogeneity. This classification captures the clinically relevant spectrum but does not represent the full diversity of vaginal bacterial communities or their differential responses to intervention. Pregnancy modeling similarly abstracts complexities including contraception use, pregnancy spacing, and multiple births.

Fourth, our model focuses on South Africa and may not generalize to other settings with different HIV epidemiology, BV prevalence, health system characteristics, or population behaviors. The framework is adaptable to other contexts, but parameters would require recalibration for application elsewhere. We project outcomes through 2050, a 27-year horizon with substantial uncertainty in underlying HIV epidemic trends, ART coverage expansion, and health system evolution.

Finally, this is a modeling study that projects potential impacts under specific assumptions rather than empirical evaluation of an implemented intervention. Model structure and parameter choices inevitably involve simplifications and uncertainties. Our results should inform development priorities and trial design but cannot substitute for empirical evaluation through clinical trials and implementation research.

### Conclusions

This modeling study suggests that vaginal microbiome restoration through LBPs could yield meaningful reductions in HIV infections and preterm births in high-burden settings, contingent on achieving sustained colonization and adequate efficacy. The findings identify duration of protection and efficacy in women with refractory dysbiosis as potentially critical product attributes, though substantial uncertainties remain given limited clinical data on products in development. Clinical trials measuring long-term microbiome stability and efficacy stratified by baseline dysbiosis severity would enable refinement of these exploratory projections. Integration of microbiome interventions into existing BV treatment and prenatal care pathways could offer an implementation approach that leverages current health system infrastructure, though real-world uptake and adherence require empirical evaluation.

---

## SUPPLEMENTAL APPENDIX 1: SUPPLEMENTAL FIGURES

**Figure S1. Age-stratified HIV infections averted by LBP intervention.**

**Figure S2. HIV incidence time series comparing LBP scenarios to baseline.**

**Figure S3. Preterm birth incidence time series comparing LBP scenarios to baseline.**

**Figure S4. Tornado plot showing sensitivity of HIV impact to key parameters, including CST IV responder rates (25%, 50%, 100%).**

---

## SUPPLEMENTAL APPENDIX 2: DETAILED MODEL SPECIFICATION

### Model Population and Demographics

The model simulates a dynamic cohort of 100,000 male and female agents from 1990 to 2050, representing the population of South Africa. Male agents are explicitly modeled to capture HIV transmission dynamics, with male circumcision status (45% prevalence based on SA data (11)) affecting both HIV transmission risk and vaginal microbiome (VMB) dynamics through partner effects.

At sexual debut, female agents are assigned a "durable" community state type (CST), representing the woman's underlying microbiome predisposition: 15% are assigned CST I (Lactobacillus crispatus-dominant, protective), and 85% are assigned non-CST I (primarily L. iners-dominant or diverse lactobacilli, less protective). This assignment reflects the distribution observed in longitudinal cohort studies (11,11) and represents a stable individual-level trait that influences susceptibility to dysbiosis throughout a woman's reproductive years.

Sexual activity and partnership formation follow age-specific patterns calibrated to South African demographic data (11). Pregnancy rates vary by age and parity according to South African fertility patterns (11), with women tracked through conception, gestation, and delivery.

### Vaginal Microbiome Module

The vaginal microbiome is represented using a simplified three-state classification based on community state types (CST): CST I (Lactobacillus crispatus-dominant, optimal), CST III (L. iners-dominant or diverse lactobacilli, intermediate), and CST IV (diverse anaerobes, dysbiotic/BV). This classification captures the clinically relevant spectrum from healthy Lactobacillus-dominant communities to dysbiosis while remaining computationally tractable. All women are assigned a durable CST at sexual debut (CST I or non-CST I, corresponding primarily to CST III), representing their baseline microbiome trajectory in the absence of dysbiosis.

#### Transitions to Dysbiosis

Women experience stochastic transitions from their durable CST to more dysbiotic states at monthly timesteps. The base transition probabilities are: CST I → CST III (10% per month) and CST III → CST IV (6% per month). These rates were calibrated to reproduce observed BV prevalence and incidence in South African cohorts (1,2,11). Transition risk is modified by sexual activity (2-fold increased risk of CST IV acquisition) and male partner circumcision status (protective effect). Women in CST IV are classified as having BV, and a subset (50%) experience symptoms (vaginal discharge, odor), which might prompt care-seeking.

#### Natural Clearance

In the absence of treatment, women in intermediary or dysbiotic states can naturally clear and return to their durable CST. Clearance from CST III to CST I occurs with a uniform distribution over 1-18 weeks. Clearance from CST IV follows a log-normal distribution (mean 2.03 months, SD 1.78 months), reflecting the highly variable natural history of BV clearance observed in longitudinal studies (11,11).

### HIV Transmission Module

HIV transmission is modeled through both sexual and vertical (mother-to-child) routes. The base probability of male-to-female HIV transmission during sex is 3% per month, calibrated to reproduce South African HIV prevalence trends from 1990-2020 (11). Transmission probability is modified by condom use (95% efficacy when used) and vaginal microbiome status through CST-specific risk multipliers. Vertical transmission from HIV-positive mothers to infants occurs at 20% per month during pregnancy in the absence of antiretroviral therapy (ART).

#### HIV Natural History

Newly infected women enter an acute infection phase with elevated viral load and transmission probability, followed by chronic infection. ART initiation follows South African treatment guidelines with scale-up from 2004 onward (11). ART duration follows a log-normal distribution (mean 8 years, SD 5 years), after which treatment interruption may occur. HIV-positive women face increased mortality, with rates stratified by ART status and CD4 count.

#### VMB-HIV Interaction Details

The model captures the well-established biological relationship between vaginal dysbiosis and HIV susceptibility/transmission through CST-specific risk multipliers. Women in CST III face 1.5-fold increased susceptibility to HIV acquisition and 1.75-fold increased probability of transmitting HIV (if infected) compared to women in CST I. Women in CST IV (BV) face 2-fold increased HIV susceptibility and 2.5-fold increased transmission probability. These relative risks were derived from meta-analyses of observational studies (7,8) and capture the mechanisms by which vaginal inflammation, epithelial disruption, and immune activation associated with dysbiosis increase HIV risk.

This bidirectional interaction creates important feedback loops: dysbiosis increases HIV acquisition risk, and HIV infection itself may increase susceptibility to dysbiosis through immune effects. The population-level consequences of this interaction are substantial: in high HIV prevalence settings, the concentration of HIV transmission risk among women with dysbiosis amplifies epidemic potential, while successful interventions that reduce dysbiosis can break this cycle.

### Pregnancy and Preterm Birth Module

Pregnancy is modeled explicitly with monthly timestep tracking from conception through delivery. Conception rates vary by age, calibrated to South African fertility data (11). Gestational age is tracked in weeks, with full-term defined as ≥37 weeks gestation.

#### Preterm Birth Risk

The baseline risk of preterm birth (delivery <37 weeks) is roughly 9%, calibrated to the rate of pre-term birth observed in South Africa (11). Vaginal microbiome status during pregnancy modifies PTB risk: women with CST IV (BV) during pregnancy face elevated relative risk of preterm birth, with the magnitude calibrated to match meta-analytic estimates (approximately 1.5-2-fold increased risk (11,11)). The model captures the timing-dependent nature of this risk: persistent BV throughout pregnancy poses greater risk than transient dysbiosis.

#### Prenatal Care

Women access prenatal care in the third month of pregnancy with 72% probability, based on South African antenatal care coverage data (11). During prenatal visits, women undergo symptom screening and, if asymptomatic, Nugent score testing.

### Standard of Care: Metronidazole Treatment

The model includes current standard-of-care BV treatment with metronidazole (MTZ), delivered through three distinct care pathways reflecting real-world clinical practice in South Africa:

#### Pathway 1: Symptomatic Care (Non-Pregnant Women)

Women experiencing symptomatic BV (CST IV with symptoms) seek care with 7.5% probability per month, calibrated to achieve a roughly 20% coverage of symptomatic BV. Those seeking care receive immediate presumptive treatment with metronidazole without requiring confirmatory testing. This pathway captures the reality that most symptomatic BV is managed syndromically in primary care settings (11).

#### Pathway 2: Prenatal Care - Symptomatic Pregnant Women

Pregnant women experiencing symptomatic BV who attend prenatal care (72% uptake) in their third month of pregnancy receive immediate MTZ treatment without Nugent testing, consistent with WHO guidelines for symptomatic BV in pregnancy (11).

#### Pathway 3: Prenatal Care - Asymptomatic Pregnant Women with BV

Asymptomatic pregnant women attending prenatal care undergo Nugent score testing to detect asymptomatic BV. The Nugent score classifies women into three categories: Normal (0-3), Intermediate (4-6), and BV (7-10). Women with Nugent scores of 7-10 (BV positive) receive MTZ treatment. Women with intermediate scores (4-6) do not receive MTZ under standard care but were evaluated as potential LBP recipients in sensitivity analyses.

#### Treatment Response

MTZ efficacy is modeled as a probability of responding to treatment, meaning successful clearance of dysbiosis with return to the woman's durable CST. Response rates vary by durable CST:
- CST I: 100% responders
- Non-CST I: 82% responders (baseline scenario)

Non-responders do not achieve microbiome shift following treatment. This captures the clinical observation that metronidazole does not result in clearance of BV microbes in some women (5,6).

### Model Calibration and Validation

#### HIV Module Calibration

The HIV transmission module was calibrated to reproduce South African HIV prevalence trends from 1990-2020 using national survey data (11). Calibration targets included overall HIV prevalence in women aged 15-49 and age-stratified prevalence. Calibration was performed by adjusting HIV transmission probabilities, ART coverage scale-up, and initial seeding until model output matched targets within 95% confidence intervals.

The calibration process involved: (1) initial parameter selection based on published literature and South African data; (2) iterative adjustment of base transmission probabilities to match epidemic rise (1990-2005); (3) fine-tuning of ART scale-up parameters to match post-2004 decline; and (4) validation of age-specific prevalence patterns against survey data.

#### BV Module Calibration

The vaginal microbiome module was calibrated to reproduce BV prevalence (approximately 30-40% in South African women (1,2)) and recurrence rates following MTZ treatment (approximately 50% recurrence within 6-12 months (5,6)). Calibration involved: (1) setting durable CST distribution (15% CST I, 85% non-CST I) based on longitudinal cohort data; (2) adjusting CST transition rates to match observed BV prevalence; (3) calibrating natural clearance rates to match spontaneous resolution patterns; and (4) tuning MTZ response rates to reproduce observed recurrence patterns.

#### Model Validation

Following calibration, we validated the model's ability to reproduce key epidemiologic patterns not used in calibration, including: HIV incidence trends over time, age-specific patterns of BV prevalence, observed correlations between BV and HIV risk in cohort studies, and preterm birth patterns by HIV status and BV status.

### Software and Computational Implementation

All simulations were conducted using Starsim version X.X (11), an open-source agent-based modeling framework implemented in Python. The model code is available at [GitHub repository]. Key computational parameters: population size (100,000 agents), time horizon (1990-2050), timestep (monthly), stochastic realizations (10 random seeds per scenario), total simulations (100: 9 LBP scenarios × 10 seeds + 10 baseline seeds). Simulations were parallelized across multiple cores. Data analysis and visualization were performed using Python (pandas, numpy, matplotlib, seaborn) and R (ggplot2, tidyverse).

### Ethical Considerations

This study involved mathematical modeling using synthetic populations and did not involve human subjects research. No ethical approval was required. All data used for calibration were derived from published aggregate statistics and did not involve individual-level patient data.

---

## REFERENCES
1. Kenyon C, Colebunders R, Crucitti T. The global epidemiology of bacterial vaginosis: a systematic review. Am J Obstet Gynecol. 2013;209(6):505-23.
2. Torrone EA, Morrison CS, Chen PL, Kwok C, Francis SC, Hayes RJ, et al. Prevalence of sexually transmitted infections and bacterial vaginosis among women in sub-Saharan Africa: an individual participant data meta-analysis of 18 HIV prevention studies. PLoS Med. 2018;15(2):e1002511.
3. Ravel J, Gajer P, Abdo Z, Schneider GM, Koenig SS, McCulle SL, et al. Vaginal microbiome of reproductive-age women. Proc Natl Acad Sci U S A. 2011;108 Suppl 1:4680-7.
4. Ma B, Forney LJ, Ravel J. Vaginal microbiome: rethinking health and disease. Annu Rev Microbiol. 2012;66:371-89.
5. Bradshaw CS, Morton AN, Hocking J, Garland SM, Morris MB, Moss LM, et al. High recurrence rates of bacterial vaginosis over the course of 12 months after oral metronidazole therapy and factors associated with recurrence. J Infect Dis. 2006;193(11):1478-86.
6. Swidsinski A, Mendling W, Loening-Baucke V, Ladhoff A, Swidsinski S, Hale LP, et al. Adherent biofilms in bacterial vaginosis. Obstet Gynecol. 2005;106(5 Pt 1):1013-23.
7. Atashili J, Poole C, Ndumbe PM, Adimora AA, Smith JS. Bacterial vaginosis and HIV acquisition: a meta-analysis of published studies. AIDS. 2008;22(11):1493-501.
8. Low N, Chersich MF, Schmidlin K, Egger M, Francis SC, van de Wijgert JH, et al. Intravaginal practices, bacterial vaginosis, and HIV infection in women: individual participant data meta-analysis. PLoS Med. 2011;8(2):e1000416.
9. Cohen CR, Lingappa JR, Baeten JM, Ngayo MO, Spiegel CA, Hong T, et al. Bacterial vaginosis associated with increased risk of female-to-male HIV-1 transmission: a prospective cohort analysis among African couples. PLoS Med. 2012;9(6):e1001251.
10. Masson L, Passmore JA, Liebenberg LJ, Werner L, Baxter C, Arnold KB, et al. Genital inflammation and the risk of HIV acquisition in women. Clin Infect Dis. 2015;61(2):260-9.
11. Leitich H, Kiss H. Asymptomatic bacterial vaginosis and intermediate flora as risk factors for adverse pregnancy outcome. Best Pract Res Clin Obstet Gynaecol. 2007;21(3):375-90.
12. Romero R, Hassan SS, Gajer P, Tarca AL, Fadrosh DW, Nikita L, et al. The vaginal microbiota of pregnant women who subsequently have spontaneous preterm labor and delivery and those with a normal delivery at term. Microbiome. 2014;2:18.
13. Goldenberg RL, Culhane JF, Iams JD, Romero R. Epidemiology and causes of preterm birth. Lancet. 2008;371(9606):75-84.
14. Leitich H, Bodner-Adler B, Brunbauer M, Kaider A, Egarter C, Husslein P. Bacterial vaginosis as a risk factor for preterm delivery: a meta-analysis. Am J Obstet Gynecol. 2003;189(1):139-47.
15. Blencowe H, Cousens S, Oestergaard MZ, Chou D, Moller AB, Narwal R, et al. National, regional, and worldwide estimates of preterm birth rates in the year 2010 with time trends since 1990 for selected countries: a systematic analysis and implications. Lancet. 2012;379(9832):2162-72.
16. Howson CP, Kinney MV, McDougall L, Lawn JE; Born Too Soon Preterm Birth Action Group. Born too soon: preterm birth matters. Reprod Health. 2013;10 Suppl 1:S1.
17. Mlisana K, Naicker N, Werner L, Roberts L, van Loggerenberg F, Baxter C, et al. Symptomatic vaginal discharge is a poor predictor of sexually transmitted infections and genital tract inflammation in high-risk women in South Africa. J Infect Dis. 2012;206(1):6-14.
18. Oduyebo OO, Anorlu RI, Ogunsola FT. The effects of antimicrobial therapy on bacterial vaginosis in non-pregnant women. Cochrane Database Syst Rev. 2009;(3):CD006055.
19. US Food and Drug Administration. Guidance for Industry: Early Clinical Trials With Live Biotherapeutic Products: Chemistry, Manufacturing, and Control Information. Silver Spring, MD: FDA; 2016.
20. US Food and Drug Administration. Guidance for Industry: Live Biotherapeutic Products - Regulatory Considerations. Silver Spring, MD: FDA; 2023.
21. Boskey ER, Cone RA, Whaley KJ, Moench TR. Origins of vaginal acidity: high D/L lactate ratio is consistent with bacteria being the primary source. Hum Reprod. 2001;16(9):1809-13.
22. O'Hanlon DE, Moench TR, Cone RA. Vaginal pH and microbicidal lactic acid when lactobacilli dominate the microbiota. PLoS One. 2013;8(11):e80074.
23. Cohen CR, Wierzbicki MR, French AL, Morris S, Newmann S, Reno H, et al. Randomized trial of lactin-V to prevent recurrence of bacterial vaginosis. N Engl J Med. 2020;382(11):1906-15.
24. Hemmerling A, Harrison W, Schroeder A, Park J, Korn A, Shiboski S, et al. Phase 2a study assessing colonization efficiency, safety, and acceptability of Lactobacillus crispatus CTV-05 (LACTIN-V) for prevention of bacterial vaginosis. Sex Transm Dis. 2010;37(11):745-50.
25. Gajer P, Brotman RM, Bai G, Sakamoto J, Schutte UM, Zhong X, et al. Temporal dynamics of the human vaginal microbiota. Sci Transl Med. 2012;4(132):132ra52.
26. Ravel J, Brotman RM, Gajer P, Ma B, Nandy M, Fadrosh DW, et al. Daily temporal dynamics of vaginal microbiota before, during and after episodes of bacterial vaginosis. Microbiome. 2013;1(1):29.
27. Jespers V, Menten J, Smet H, Poradosú S, Abdellati S, Verhelst R, et al. Quantification of bacterial species of the vaginal microbiome in different groups of women, using nucleic acid amplification tests. BMC Microbiol. 2012;12:83.
28. Lennard K, Dabee S, Barnabas SL, Havyarimana E, Blakney A, Jaumdally SZ, et al. Microbial composition predicts genital tract inflammation and persistent bacterial vaginosis in South African adolescent females. Infect Immun. 2018;86(1):e00410-17.
29. Hillier SL, Nugent RP, Eschenbach DA, Krohn MA, Gibbs RS, Martin DH, et al. Association between bacterial vaginosis and preterm delivery of a low-birth-weight infant. N Engl J Med. 1995;333(11):1737-42.
30. Donders GG, Van Calsteren K, Bellen G, Reybrouck R, Van den Bosch T, Riphagen I, et al. Predictive value for preterm birth of abnormal vaginal flora, bacterial vaginosis and aerobic vaginitis during the first trimester of pregnancy. BJOG. 2009;116(10):1315-24.
31. Grant RM, Lama JR, Anderson PL, McMahan V, Liu AY, Vargas L, et al. Preexposure chemoprophylaxis for HIV prevention in men who have sex with men. N Engl J Med. 2010;363(11):2587-99.
32. Baeten JM, Donnell D, Ndase P, Mugo NR, Campbell JD, Wangisi J, et al. Antiretroviral prophylaxis for HIV prevention in heterosexual men and women. N Engl J Med. 2012;367(5):399-410.
33. Romero R, Nicolaides K, Conde-Agudelo A, Tabor A, O'Brien JM, Cetingoz E, et al. Vaginal progesterone in women with an asymptomatic sonographic short cervix in the midtrimester decreases preterm delivery and neonatal morbidity: a systematic review and metaanalysis of individual patient data. Am J Obstet Gynecol. 2012;206(2):124.e1-19.
34. Shisana O, Rehle T, Simbayi LC, Zuma K, Jooste S, Zungu N, et al. South African National HIV Prevalence, Incidence and Behaviour Survey, 2012. Cape Town: HSRC Press; 2014.
35. Africa CW, Nel J, Stemmet M. Anaerobes and bacterial vaginosis in pregnancy: virulence factors contributing to vaginal colonisation. Int J Environ Res Public Health. 2014;11(7):6979-7000.
36. Statistics South Africa. Mid-year population estimates 2022. Statistical release P0302. Pretoria: Stats SA; 2022.
37. Moultrie TA, Dorrington RE, Hill AG, Hill K, Timæus IM, Zaba B, editors. Tools for Demographic Estimation. Paris: International Union for the Scientific Study of Population; 2013.
38. Schwebke JR, Desmond R. Natural history of asymptomatic bacterial vaginosis in a high-risk group of women. Sex Transm Dis. 2007;34(5):277-81.
39. Brotman RM, Ravel J, Cone RA, Zenilman JM. Rapid fluctuation of the vaginal microbiota measured by Gram stain analysis. Sex Transm Infect. 2010;86(4):297-302.
40. Joint United Nations Programme on HIV/AIDS (UNAIDS). AIDSinfo: Global data on HIV epidemiology and response. Geneva: UNAIDS; 2022. Available from: https://aidsinfo.unaids.org/
41. Johnson LF, Dorrington RE, Moolla H. HIV epidemic drivers in South Africa: A model-based evaluation of factors accounting for inter-provincial differences in HIV prevalence and incidence trends. South Afr J HIV Med. 2017;18(1):a695.
42. National Department of Health, South Africa. National Antenatal Sentinel HIV and Syphilis Survey Report 2019. Pretoria: NDoH; 2020.
43. World Health Organization. Guidelines for the management of symptomatic sexually transmitted infections. Geneva: WHO; 2021.
44. World Health Organization. WHO recommendation on the diagnosis and treatment of bacterial vaginosis in pregnant women. Geneva: WHO; 2020.
45. Kerr CC, Solera-Deuchar I, Kaminskas R, Nachlas S, Stuart RM, Klein DJ. Starsim: an agent-based framework for multi-scale simulation of infectious disease and health systems. medRxiv [Preprint]. 2024. doi: 10.1101/2024.xx.xxxx.
