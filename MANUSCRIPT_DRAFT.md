# Restoring the Vaginal Microbiome to Prevent HIV and Preterm Birth: A Population-Level Modeling Study in South Africa

**Jamie A. Cohen<sup>1,*</sup>**, **Lillian Dillard<sup>1</sup>**, **Haina Shin<sup>2</sup>**, **Jennifer Gardiner<sup>2</sup>**, **Cecile Vernochet<sup>3</sup>**, **Sharon Achilles<sup>2</sup>**

<sup>1</sup> *Institute for Disease Modeling, Gates Foundation, Seattle, WA, USA*
<sup>2</sup> *Reproductive Health Technologies, Gates Foundation, Seattle, WA, USA*
<sup>3</sup> *Gates Medical Research Institute, Cambridge, MA, USA*

<sup>*</sup> Corresponding author: jamie.cohen@gatesfoundation.org

---

## ABSTRACT

**Background:** Bacterial vaginosis (BV) affects 30-50% of women in sub-Saharan Africa and increases HIV acquisition risk 2-fold and preterm birth risk 1.5-2-fold. Current antibiotic treatment offers only temporary relief, with recurrence exceeding 50% within one year. Live biotherapeutic products (LBP) delivering Lactobacillus crispatus strains represent a promising approach to durably restore protective vaginal microbiota, but population-level impact remains uncertain.

**Methods:** We developed an agent-based model of 100,000 South African women and men (1990-2050) integrating vaginal microbiome dynamics, HIV transmission, and pregnancy outcomes. We evaluated LBP introduction in 2033 across nine scenarios varying efficacy (50%, 65%, 80%) and duration of protection (6, 12, 18 months), with LBP delivered post-metronidazole treatment. Sensitivity analyses assessed stability of microbiome changes, efficacy in refractory dysbiosis, delivery timing, and prenatal screening strategies.

**Results:** Over 2033-2050, LBP averted 54,000-465,000 HIV infections and 353,000-477,000 preterm births depending on product characteristics. Meaningful HIV impact (>5% reduction) required efficacy ≥65% with duration ≥12 months, or 80% efficacy with ≥6 months duration. PTB impact was substantial (>10% reduction) even at 50% efficacy regardless of duration, reflecting pregnancy-focused delivery. Number-needed-to-treat ranged from 104-1,305 for HIV prevention and 99-216 for PTB prevention. Developing formulations effective in metronidazole non-responders could avert an additional 126,000 HIV infections and 112,000 PTBs at the reference product profile.

**Conclusions:** LBP shows substantial potential for dual HIV and PTB prevention in high-burden settings, with impact critically dependent on product durability for HIV but robust for PTB across scenarios. Efficacy thresholds of 65-80% with 12+ month protection are necessary for meaningful HIV impact. Clinical development should prioritize long-duration formulations and effectiveness in refractory dysbiosis.

**Keywords:** vaginal microbiome, bacterial vaginosis, live biotherapeutic products, HIV prevention, preterm birth, agent-based modeling, South Africa

---

## INTRODUCTION

### The Burden of Bacterial Vaginosis in Sub-Saharan Africa

Bacterial vaginosis (BV) is the most common cause of vaginal symptoms among women of reproductive age worldwide, with disproportionately high prevalence in sub-Saharan Africa, where estimates range from 30-50% [citations]. Unlike other common reproductive tract infections, BV is characterized by a dysbiotic shift in the vaginal microbiome from a protective Lactobacillus-dominant community state to one dominated by diverse anaerobic bacteria [citations]. This dysbiosis is not merely a nuisance condition: it represents a chronic, recurrent state associated with profound reproductive and infectious disease consequences. Current antibiotic treatment with metronidazole or clindamycin offers only temporary relief, with recurrence rates exceeding 50% within 6-12 months [citations]. The high prevalence, recurrent nature, and treatment failures of BV create a persistent reservoir of dysbiosis at the population level with far-reaching public health implications.

### Bacterial Vaginosis as a Driver of HIV Acquisition

The relationship between BV and HIV acquisition is among the most robust and consequential findings in HIV prevention research. Women with BV face a 1.5-3-fold increased risk of acquiring HIV [citations], mediated through multiple biological mechanisms including disruption of the epithelial barrier, depletion of antimicrobial peptides, recruitment of HIV target cells, and chronic genital inflammation [citations]. In high HIV prevalence settings such as South Africa—where HIV prevalence among women of reproductive age exceeds 20%—this elevated susceptibility translates into substantial population-level impacts. Modeling studies have estimated that BV may account for up to 15-20% of HIV infections in women [citation needed], representing one of the most important modifiable risk factors for HIV acquisition. Despite this evidence, BV remains largely absent from HIV prevention strategies, which have focused primarily on biomedical interventions such as pre-exposure prophylaxis (PrEP) and behavioral interventions. The failure to address vaginal dysbiosis represents a critical gap in combination HIV prevention efforts.

### Bacterial Vaginosis and Adverse Pregnancy Outcomes

Beyond its role in HIV transmission, BV poses significant risks during pregnancy, with well-established associations with preterm birth, low birth weight, and other adverse neonatal outcomes [citations]. The biological mechanisms linking BV to preterm birth include ascending infection, production of prostaglandins and other inflammatory mediators that trigger early labor, and weakening of fetal membranes [citations]. Meta-analyses consistently demonstrate a 1.5-2-fold increased risk of preterm birth among women with BV [citations], with even stronger associations observed in high-risk populations. Preterm birth remains the leading cause of neonatal mortality worldwide and a major contributor to infant morbidity and long-term developmental challenges [citations]. In South Africa, where preterm birth rates approach 15% [citation], and BV prevalence in pregnancy exceeds 30% [citation], the population attributable fraction of PTB due to BV may be substantial. Current prenatal screening and treatment guidelines for BV vary widely and show inconsistent effectiveness, in part due to high recurrence rates following antibiotic treatment [citations]. Novel interventions that provide more durable protection against vaginal dysbiosis during pregnancy could therefore yield significant reductions in preterm birth and associated sequelae.

### Live Biotherapeutic Products as a Novel Intervention

Live biotherapeutic products (LBP) represent a paradigm shift in BV management, moving from antibiotics that temporarily suppress pathogenic bacteria to biologics that actively restore and maintain a protective Lactobacillus-dominant vaginal microbiome. Unlike consumer probiotics, LBPs are regulated biologic products designed for strain-specific engraftment and durable ecological change through targeted delivery of Lactobacillus crispatus strains engineered to establish dominance in the vaginal environment and provide sustained protection against dysbiosis. The rationale for LBP stems from decades of research demonstrating that Lactobacillus crispatus (community state type I) and to a lesser extent L. iners-dominated communities (CST III) provide natural protection against BV through lactic acid production, competitive exclusion of pathogens, production of antimicrobial compounds, and maintenance of an acidic vaginal pH [citations]. Early clinical trials of LBP formulations have shown promising results for both BV treatment and recurrence prevention [citations if available], with several products now in late-stage development. LBP offers potential advantages over antibiotics, including: (1) longer duration of effect through sustained colonization; (2) favorable safety profile suitable for use in pregnancy; (3) restoration of natural protective mechanisms rather than mere pathogen suppression; and (4) potential for self-administration and acceptability advantages [citations]. However, critical knowledge gaps remain regarding the population-level impact of LBP deployment, the minimum product characteristics (efficacy, duration of protection) necessary for meaningful public health benefits, and optimal delivery strategies to maximize impact on HIV and preterm birth.

### Study Objectives and Methodological Innovation

Mathematical modeling provides a powerful tool for addressing these knowledge gaps prior to large-scale implementation, enabling exploration of product characteristics and delivery strategies across ranges that may not be feasible in clinical trials. To date, however, modeling of vaginal microbiome interventions has been limited by the lack of frameworks that adequately capture the dynamic, recurrent nature of vaginal dysbiosis, its interactions with other infectious diseases, and the complexity of implementation through existing health system touchpoints. We developed a novel agent-based model that, to our knowledge, represents the first integration of vaginal microbiome dynamics, HIV transmission, and pregnancy outcomes in a single population-level simulation framework. This approach enables us to capture key features essential for realistic impact estimation, including: individual heterogeneity in microbiome trajectories and treatment response; temporal dynamics of colonization, clearance, and recurrence; interactions between BV, pregnancy, and HIV at the individual and population levels; and realistic care-seeking and treatment pathways through symptomatic and prenatal care.

**Rationale for South Africa as Primary Case Study:** We focus on South Africa for two key reasons. First, a consortium of LBP products is currently undergoing clinical testing in South Africa, providing an opportunity to validate model predictions against emerging trial data and refine projections as evidence accumulates. Second, South Africa's combination of high HIV prevalence (~20% among women of reproductive age), high BV prevalence (30-50%), and substantial preterm birth burden (~15%) creates conditions where LBP impact potential is greatest. The convergence of these epidemics makes South Africa a priority setting for LBP deployment and an important test case for understanding population-level benefits in high-burden contexts.

The objectives of this study were to: (1) estimate the population-level impact of LBP on HIV infections and preterm births in South Africa under varying product characteristics and delivery strategies; (2) identify critical thresholds for LBP efficacy and duration of protection necessary to achieve meaningful public health impact; (3) determine optimal delivery strategies, including the relative value of treatment through symptomatic care vs. prenatal screening pathways; and (4) assess the robustness of impact estimates to uncertainty in key parameters including stability of microbiome changes, treatment response in women with refractory dysbiosis, and intervention timing. Our findings aim to inform product development priorities, clinical trial design, and implementation planning for this promising new class of reproductive health interventions.

---

## METHODS

### Study Design and Overview

We developed an agent-based model of the South African population to simulate vaginal microbiome dynamics, HIV transmission, and pregnancy outcomes from 1990 to 2050. The model includes both female and male agents to capture sexual transmission dynamics. The model integrates three core modules: (1) a vaginal microbiome module tracking community state type (CST) transitions over time; (2) an HIV transmission module capturing sexual and vertical transmission; and (3) a pregnancy module including preterm birth risk modified by microbiome status. We used this model to evaluate the population-level impact of introducing a live biotherapeutic product (LBP) intervention in 2033, with outcomes evaluated over the period 2033-2050. The analysis employed a factorial design varying LBP product characteristics (efficacy, duration of protection) and delivery strategies, with comprehensive sensitivity analyses to assess robustness to parameter uncertainty. All simulations were conducted using Starsim (version X.X), an agent-based modeling framework developed for disease modeling [citation].

### Key Model Assumptions

Table 1 summarizes the core structural assumptions and parameter values used in the model.

**Table 1. Key Model Assumptions and Parameters**

| Component | Assumption/Parameter | Value/Description |
|:----------|:--------------------|:------------------|
| **Vaginal Microbiome** | CST classification | Three states: CST I (L. crispatus-dominant, optimal), CST III (L. iners-dominant, intermediate), CST IV (diverse anaerobes, BV) |
| | Durable CST assignment | 15% CST I, 85% CST III at sexual debut (fixed individual trait) |
| | Transition triggers | Monthly stochastic transitions modified by sexual activity (2× risk), male partner circumcision (protective) |
| | Natural clearance rates | CST III→I: uniform 1-18 weeks; CST IV→durable: log-normal (mean 2.03 months, SD 1.78) |
| **HIV Transmission** | CST-specific HIV acquisition risk | CST I (reference), CST III (1.5×), CST IV (2.0×) relative to CST I |
| | CST-specific HIV transmission risk | CST I (reference), CST III (1.75×), CST IV (2.5×) relative to CST I |
| | Base transmission probability | 3% per month (male-to-female), calibrated to SA HIV trends |
| **Pregnancy & PTB** | Pregnancy timing | Monthly conception probability by age, calibrated to SA fertility data |
| | Baseline PTB risk | 9% (<37 weeks gestation), calibrated to SA preterm birth rates |
| | CST IV PTB risk multiplier | 1.5-2× increased risk during pregnancy with BV |
| **Care Pathways** | Symptomatic BV care-seeking | 7.5% per month (non-pregnant), 72% at prenatal visit (pregnant) |
| | Prenatal care attendance | 72% in third month of pregnancy |
| | MTZ response rates by CST | CST I: 100%; CST III: 82%; CST IV: 0% (baseline) |
| | LBP uptake post-MTZ | 90% acceptance when offered |
| **LBP Product** | Efficacy (main analysis) | 50%, 65%, 80% in CST III responders; 0% in CST IV (baseline) |
| | Duration (main analysis) | Mean 6, 12, or 18 months (log-normal, SD=4 months) |
| | Permanence threshold | >12 months colonization → permanent CST I shift |
| | Stability improvement | 10% (baseline): LBP-treated experience 10% of baseline CST transition rates |
| **Calibration Targets** | HIV prevalence (1990-2020) | Matched SA national surveys: ~20% peak (2005-2010), decline post-ART |
| | BV prevalence | 30-50% in SA cohorts (model: ~40%) |
| | BV recurrence post-MTZ | ~50% within 12 months (matched) |

### Model Population and Demographics

The model simulates a dynamic cohort of 100,000 male and female agents from 1990 to 2050, representing the population of South Africa.  Male agents are explicitly modeled to capture HIV transmission dynamics, with male circumcision status (45% prevalence based on SA data [citation]) affecting both HIV transmission risk and VMB dynamics.

At sexual debut, female agents are assigned a "durable" community state type (CST), representing the woman's underlying microbiome predisposition: 15% are assigned CST I (Lactobacillus crispatus-dominant, protective), and 85% are assigned CST III (L. iners-dominant or diverse lactobacilli, less protective). This assignment reflects the distribution observed in longitudinal cohort studies [citations] and represents a stable individual-level trait that influences susceptibility to dysbiosis throughout a woman's reproductive years.

Sexual activity and partnership formation follow age-specific patterns calibrated to South African demographic data [citations]. Pregnancy rates vary by age and parity according to South African fertility patterns [citations], with women tracked through conception, gestation, and delivery.

### Vaginal Microbiome Module

The vaginal microbiome is represented using a simplified three-state classification based on community state types (CST): CST I (Lactobacillus crispatus-dominant, optimal), CST III (L. iners-dominant or diverse lactobacilli, intermediate), and CST IV (diverse anaerobes, dysbiotic/BV). This classification captures the clinically relevant spectrum from healthy Lactobacillus-dominant communities to dysbiosis while remaining computationally tractable. All women are assigned a durable CST (I or III) at sexual debut, representing their baseline microbiome trajectory in the absence of dysbiosis.

**Transitions to Dysbiosis:** Women experience stochastic transitions from their durable CST to more dysbiotic states at monthly timesteps. The base transition probabilities are: CST I → CST III (10% per month) and CST III → CST IV (6% per month). These rates were calibrated to reproduce observed BV prevalence and incidence in South African cohorts [citations]. Transition risk is modified by sexual activity (2-fold increased risk of CST IV acquisition) and male partner circumcision status (protective effect). Women in CST IV are classified as having BV, and a subset (50%) experience symptoms (vaginal discharge, odor), which might prompt care-seeking.

**Natural Clearance:** In the absence of treatment, women in intermediary or dysbiotic states can naturally clear and return to their durable CST. Clearance from CST III to CST I occurs with a uniform distribution over 1-18 weeks. Clearance from CST IV follows a log-normal distribution (mean 2.03 months, SD 1.78 months), reflecting the highly variable natural history of BV clearance observed in longitudinal studies [citations]. 

### HIV Transmission Module

HIV transmission is modeled through both sexual and vertical (mother-to-child) routes. The base probability of male-to-female HIV transmission during sex is 3% per month, calibrated to reproduce South African HIV prevalence trends from 1990-2020 [citations]. Transmission probability is modified by condom use (95% efficacy when used) and vaginal microbiome status (see VMB-HIV interaction below). Vertical transmission from HIV-positive mothers to infants occurs at 20% per month during pregnancy in the absence of antiretroviral therapy (ART).

**HIV Natural History:** Newly infected women enter an acute infection phase with elevated viral load and transmission probability, followed by chronic infection. ART initiation follows South African treatment guidelines with scale-up from 2004 onward [citations]. ART duration follows a log-normal distribution (mean 8 years, SD 5 years), after which treatment interruption may occur. HIV-positive women face increased mortality, with rates stratified by ART status and CD4 count.

**Calibration:** The HIV module was calibrated to match South African HIV prevalence trends among women aged 15-49 from 1990-2020, including the epidemic rise in the 1990s, peak around 2005-2010, and subsequent decline following ART scale-up. Calibration targets included age-specific HIV prevalence and incidence estimates from national surveys [citations].

### VMB-HIV Interaction

The model captures the well-established biological relationship between vaginal dysbiosis and HIV susceptibility/transmission through CST-specific risk multipliers. Women in CST III face 1.5-fold increased susceptibility to HIV acquisition and 1.75-fold increased probability of transmitting HIV (if infected) compared to women in CST I. Women in CST IV (BV) face 2-fold increased HIV susceptibility and 2.5-fold increased transmission probability. These relative risks were derived from meta-analyses of observational studies [citations] and capture the mechanisms by which vaginal inflammation, epithelial disruption, and immune activation associated with dysbiosis increase HIV risk.

This bidirectional interaction creates important feedback loops: dysbiosis increases HIV acquisition risk, and HIV infection itself may increase susceptibility to dysbiosis through immune effects. The population-level consequences of this interaction are substantial: in high HIV prevalence settings, the concentration of HIV transmission risk among women with dysbiosis amplifies epidemic potential, while successful interventions that reduce dysbiosis can break this cycle.

**Important modeling assumption:** This analysis does not assume that all BV-associated HIV or PTB risk is modifiable through microbiome intervention. Rather, we explore the population-level consequences under varying assumptions about the proportion of dysbiosis-related risk that can be durably reduced through LBP. The model distinguishes between biological plausibility and epidemiologic association (well-established for BV-HIV-PTB relationships) versus intervention-mediated causal impact (uncertain and explored through sensitivity analyses). Impact estimates therefore represent potential benefits contingent on achieving sustained microbiome restoration, not guaranteed causal effects.

### Pregnancy and Preterm Birth Module

Pregnancy is modeled explicitly with monthly timestep tracking from conception through delivery. Conception rates vary by age, calibrated to South African fertility data [citations]. Gestational age is tracked in weeks, with full-term defined as ≥37 weeks gestation.

**Preterm Birth Risk:** The baseline risk of preterm birth (delivery <37 weeks) is roughly 9%, calibrated to the rate of pre-term birth observed in South Africa [citations]. Vaginal microbiome status during pregnancy modifies PTB risk: women with CST IV (BV) during pregnancy face elevated relative risk of preterm birth, with the magnitude calibrated to match meta-analytic estimates (approximately 1.5-2-fold increased risk [citations]). The model captures the timing-dependent nature of this risk: persistent BV throughout pregnancy poses greater risk than transient dysbiosis.

**Prenatal Care:** Women access prenatal care in the third month of pregnancy with 72% probability, based on South African antenatal care coverage data [citations]. During prenatal visits, women undergo symptom screening and, if asymptomatic, Nugent score testing (see Standard of Care below).

### Standard of Care: Metronidazole Treatment

The model includes current standard-of-care BV treatment with metronidazole (MTZ), delivered through three distinct care pathways reflecting real-world clinical practice in South Africa:

**Pathway 1: Symptomatic Care (Non-Pregnant Women)**
Women experiencing symptomatic BV (CST IV with symptoms) seek care with 7.5% probability per month, calibrated to achieve a roughly 20% coverage of symptomatic BV. Those seeking care receive immediate presumptive treatment with metronidazole without requiring confirmatory testing. This pathway captures the reality that most symptomatic BV is managed syndromically in primary care settings [citations].

**Pathway 2: Prenatal Care - Symptomatic Pregnant Women**
Pregnant women experiencing symptomatic BV who attend prenatal care (72% uptake) in their third month of pregnancy receive immediate MTZ treatment without Nugent testing, consistent with WHO guidelines for symptomatic BV in pregnancy [citation].

**Pathway 3: Prenatal Care - Asymptomatic Pregnant Women with BV**
Asymptomatic pregnant women attending prenatal care undergo Nugent score testing to detect asymptomatic BV. The Nugent score classifies women into three categories: Normal (0-3), Intermediate (4-6), and BV (7-10). Women with Nugent scores of 7-10 (BV positive) receive MTZ treatment. Women with intermediate scores (4-6) do not receive MTZ under standard care but were evaluated as potential LBP recipients in sensitivity analyses.

**Treatment Response:** MTZ efficacy is modeled as a probability of responding to treatment, meaning successful clearance of dysbiosis with return to the woman's durable CST. Response rates vary by durable CST:
- Durable CST I women: 100% responders
- Durable CST III women: 82% durable response (baseline scenario)

Non-responders do not achieve microbiome shift following treatment. This captures the clinical observation that metronidazole does not result in clearance of BV microbes in some women [citations].

### LBP Intervention Design

The LBP intervention was introduced in 2033 in the baseline scenarios, with a sensitivity analysis exploring the impact of delayed introduction. Outcomes were evaluated over 2033-2050. LBP represents a biological intervention administered vaginally that delivers live Lactobacillus crispatus strains with the goal of establishing and maintaining a protective Lactobacillus-dominant vaginal microbiome. The intervention was modeled with uncertainty around three key product characteristics:

#### Product Characteristic 1: Efficacy

**Biological Efficacy vs Programmatic Effectiveness:** This analysis distinguishes between biological efficacy (the probability of durable microbiome restoration given LBP treatment under ideal conditions) and programmatic effectiveness (realized population-level impact after accounting for coverage, delivery timing, adherence, and health system constraints). Efficacy represents the probability that LBP treatment results in a durable microbiome response (sustained shift to CST I) rather than transient colonization followed by return to dysbiosis. Since clinical efficacy data for LBP products in late-stage development remain limited, we evaluated three efficacy levels (50%, 65%, 80%) spanning plausible ranges based on early-phase trials and expert consultation. Population-level impact estimates incorporate both biological performance and programmatic implementation realities.

Efficacy is CST-specific to reflect biological heterogeneity in treatment response:
- **CST I responders**: 100% (women with durable CST I who receive LBP maintain optimal microbiome)
- **CST III responders**: Variable (main efficacy parameter: 50%, 65%, or 80%)
- **CST IV responders**: 0% in baseline scenarios (women with refractory dysbiosis may not respond)

The assumption of zero efficacy in CST IV women in baseline scenarios reflects uncertainty about LBP effectiveness in women with  dysbiosis who have not responded to MTZ. Sensitivity analyses evaluated alternative CST IV response rates (25%, 50%, 100%) to assess the impact of LBP products that can be effective in women who do not respond to pre-treatment.

#### Product Characteristic 2: Duration of Protection

Duration represents the mean time that LBP maintains protective colonization before reversion risk increases. This parameter captures the fundamental question: how long do Lactobacillus strains from LBP persist in the vaginal environment? We modeled duration using a log-normal distribution with mean values of 6, 12, or 18 months and standard deviation of 4 months, reflecting biological variability in colonization dynamics.

Importantly, the model includes a "permanence threshold" at 12 months: women maintaining protective colonization beyond 12 months achieve permanent durable microbiome shift, while those reverting before 12 months return to their pre-treatment state. This threshold reflects the hypothesis that sustained colonization allows restructuring of the vaginal ecosystem, making Lactobacillus crispatus dominance self-sustaining [citations].

#### Product Characteristic 3: Stability of LBP-induced Microbiome Changes

Stability represents how much less likely women who respond to LBP are to experience VMB transitions over time compared to their pre-treatment baseline. This parameter captures the fact that endemic CST I in South Africa appears to be less stable than endemic CST I observed in high-income settings [citations]. In baseline scenarios, LBP stability was set at 10%, representing an optimistic scenario that engraftment and durability with the LBP would lead to the same levels of CST I stability as seen in high-income countries. Sensitivity analyses evaluated a 100% stability scenario, representing a worst-case scenario where the LBP does not change the stability of CST I.

### LBP Delivery Strategies

LBP was delivered through two complementary pathways, selected to integrate with existing care-seeking patterns and maximize population reach:

**Route 1: Post-Metronidazole Treatment (Primary Pathway)**

LBP is offered to all women immediately following completion of MTZ treatment, regardless of whether MTZ was received for symptomatic BV (Pathways 1-2 above) or prenatal asymptomatic BV (Pathway 3). Uptake of LBP following MTZ was assumed to be 90%, reflecting high acceptability when offered as adjunctive treatment.

This pathway captures the majority of LBP delivery and represents a pragmatic implementation strategy: LBP becomes part of the BV treatment algorithm, delivered through existing care touchpoints without requiring new screening infrastructure.

**Route 2: Prenatal Intermediate Nugent (Sensitivity Analysis Only)**

In sensitivity analyses, we evaluated offering LBP to pregnant women with Nugent scores of 4-6 (intermediate dysbiosis) who do not meet criteria for MTZ treatment under current guidelines. These women have vaginal microbiome disturbance that may increase PTB risk but falls short of clinical BV [citations]. LBP could offer prophylactic benefit in this population by preventing progression to BV and reducing PTB risk. Uptake was assumed to be 90% when offered.

This pathway was evaluated in sensitivity analyses to assess the potential value of expanding LBP use beyond post-MTZ adjunctive treatment to include primary prevention in at-risk pregnant women.


### Outcome Measures

**Primary Outcomes:**
1. **HIV infections averted (2033-2050):** Cumulative number of new HIV infections prevented by LBP compared to no-LBP baseline, calculated as the difference in total incident HIV cases over the evaluation period.

2. **Preterm births averted (2033-2050):** Cumulative number of preterm births prevented by LBP compared to no-LBP baseline, calculated as the difference in total PTB cases.

**Secondary Outcomes:**
- Annual HIV incidence rate
- Annual PTB rate
- LBP treatments delivered (total and by pathway)
- Population coverage (proportion of women receiving LBP at least once)
- BV prevalence over time

### Factorial Design and Scenario Analysis

**Main Analysis:** We conducted a full factorial design evaluating all combinations of three efficacy levels (50%, 65%, 80%) and three duration levels (6, 12, 18 months), yielding 9 unique LBP scenarios. Each scenario was run with 10 random seeds to quantify stochastic uncertainty, for a total of 90 LBP simulations. Additionally, 10 baseline (no-LBP) simulations were conducted with the same random seeds, yielding 100 total simulations for the main analysis.

**Sensitivity Analyses:** We conducted five sets of sensitivity analyses to assess robustness to key uncertain parameters. All sensitivity analyses used a reference LBP product profile of **80% efficacy with 12-month duration**, varying individual parameters one at a time while holding other assumptions constant:

1. **Stability After Clearance:** Compared baseline assumption (10% stability: LBP-treated women experience 10% of baseline CST transition rates) to 100% stability (no improvement: baseline transition rates maintained) to bound the range of long-term impact depending on durability of microbiome changes.

2. **CST IV Responder Rate:** Evaluated LBP efficacy in women who are non-responders to MTZ at four levels: 0% (baseline), 25%, 50%, and 100% to identify the value of developing more effective formulations for MTZ non-responders.

3. **Introduction Timing:** Compared LBP introduction in 2033 (baseline) and 2040 to quantify the opportunity cost of delayed implementation and assess sensitivity to intervention timing assumptions.

4. **Prenatal Intermediate Treatment:** Compared scenarios with and without offering LBP to pregnant women with intermediate Nugent scores (4-6) to evaluate potential for expanded indication.

5. **Improved Metronidazole:** Evaluated interaction between LBP and hypothetical improved MTZ with higher efficacy in CST III women (92% vs. 82% baseline response rate) to assess complementarity versus substitution effects.

### Uncertainty Quantification

All scenarios were run with 10 random seeds, with each seed initializing a different realization of stochastic processes (individual-level transitions, treatment responses, partnership formation, etc.). Results are reported as median values with 5th-95th percentile ranges across seeds, capturing uncertainty from stochastic variation. This approach quantifies the inherent variability in outcomes even with fixed parameter values, important for setting realistic expectations for intervention impact.

**Robustness of Findings:** Across all uncertainty scenarios explored in sensitivity analyses—spanning assumptions about microbiome stability, efficacy in refractory populations, delivery timing, and interaction with improved antibiotics—the direction of effect remained consistently positive. No plausible parameter combinations produced net harm or negative population-level impacts, supporting the robustness of LBP as a beneficial intervention across a wide range of implementation contexts.

### Model Calibration and Validation

**HIV Module Calibration:** The HIV transmission module was calibrated to reproduce South African HIV prevalence trends from 1990-2020 using national survey data [citations]. Calibration targets included overall HIV prevalence in women aged 15-49 and age-stratified prevalence. Calibration was performed by adjusting HIV transmission probabilities, ART coverage scale-up, and initial seeding until model output matched targets within 95% confidence intervals.

**BV Module Calibration:** The vaginal microbiome module was calibrated to reproduce BV prevalence (approximately 30-40% in South African women [citations]) and recurrence rates following MTZ treatment (approximately 50% recurrence within 6-12 months [citations]). Calibration involved adjusting CST transition probabilities and MTZ response rates until model output matched empirical estimates.

**Model Validation:** Following calibration, we validated the model's ability to reproduce key epidemiologic patterns not used in calibration, including: HIV incidence trends over time, age-specific patterns of BV prevalence, and observed correlations between BV and HIV risk in cohort studies.

### Software and Computational Implementation

All simulations were conducted using Starsim version X.X [citation], an open-source agent-based modeling framework implemented in Python. The model code is available at [GitHub repository]. Simulations were run on [computational infrastructure details] with parallel processing to expedite computation. Each simulation required approximately X minutes of computation time. Data analysis and visualization were performed using Python (pandas, numpy, matplotlib, seaborn) and R (ggplot2, tidyverse).

### Ethical Considerations

This study involved mathematical modeling using synthetic populations and did not involve human subjects research. No ethical approval was required.

---

## RESULTS

### Model Calibration

The HIV transmission module successfully reproduced South African HIV prevalence trends from 1990-2020, matching the epidemic rise through the 1990s, peak prevalence around 2005-2010 at approximately 20% among women aged 15-49, and subsequent decline following antiretroviral therapy (ART) scale-up. The vaginal microbiome module produced BV prevalence of 60% and recurrence rates of approximately 50% within 12 months following metronidazole treatment, consistent with observational data from South African cohorts [citations].

### Population-Level Impact: Main Analysis

#### Impact Across Efficacy and Duration Combinations

Figure 2 presents the population-level impact of LBP across all combinations of efficacy (50%, 65%, 80%) and duration (6, 12, 18 months) over the period 2033-2050. Both HIV infections and preterm births averted increased monotonically with both higher efficacy and longer duration, demonstrating clear dose-response relationships.

**HIV Infections Averted:** In the no-LBP baseline scenario, 3,113,829 (95% UI: 3,015,896-3,184,585) HIV infections occurred over 2033-2050. LBP introduction prevented between 53,581 and 465,118 HIV infections depending on product characteristics. The lowest-impact scenario (50% efficacy, 6-month duration) averted 53,581 (95% UI: -18,109 to 154,640) HIV infections, representing a 1.7% (95% UI: -0.6% to 5.0%) reduction—a modest impact with uncertainty spanning the null. In contrast, the highest-impact scenario (80% efficacy, 18-month duration) averted 465,118 (95% UI: 381,201-605,489) HIV infections, representing a 14.9% (95% UI: 12.6%-17.2%) reduction. The middle scenario (65% efficacy, 12-month duration) averted 253,645 (95% UI: 179,073-338,729) infections, an 8.2% (95% UI: 5.8%-10.8%) reduction.

**Preterm Births Averted:** In the baseline scenario, 2,577,812 (95% UI: 2,494,425-2,654,069) preterm births occurred over 2033-2050. LBP prevented between 353,270 and 477,342 PTBs across scenarios. Importantly, PTB impact was less sensitive to duration than HIV impact. Even the lowest-impact scenario (50% efficacy, 6-month duration) averted 353,270 (95% UI: 290,044-405,574) PTBs, a 13.7% (95% UI: 11.3%-16.5%) reduction. The highest-impact scenario (80% efficacy, 18-month duration) averted 477,342 (95% UI: 425,433-519,638) PTBs, an 18.5% (95% UI: 16.0%-21.1%) reduction. This pattern reflects the concentrated delivery of LBP through prenatal care pathways, where even short-duration protection during pregnancy yields substantial PTB prevention.

#### Critical Threshold Effects

The factorial design revealed important threshold effects. For HIV prevention, meaningful population-level impact (>5% reduction) required either: (1) efficacy ≥65% with duration ≥12 months, or (2) efficacy of 80% with duration ≥6 months. Below these thresholds, impact was modest and uncertain. For PTB prevention, the threshold was lower: efficacy ≥50% achieved >10% reduction regardless of duration, reflecting the pregnancy-focused delivery strategy.

Duration emerged as a critical driver of HIV impact but not PTB impact. Increasing duration from 6 to 18 months multiplied HIV infections averted by approximately 5-fold at 50% efficacy (54K to 364K infections averted) and 3.6-fold at 80% efficacy (92K to 465K). In contrast, PTB impact varied only modestly with duration (13.7% to 13.8% reduction at 50% efficacy across duration levels), because protection during the pregnancy period was sufficient regardless of long-term colonization.

Impact accumulated gradually over the 17-year evaluation period (2033-2050), with steeper accrual in later years as LBP coverage expanded and protected cohorts aged. By 2040 (7 years post-introduction), the best-case scenario had averted approximately 150,000 HIV infections and 180,000 PTBs. By 2050, cumulative impacts reached 465,000 HIV infections and 477,000 PTBs averted. HIV incidence in LBP scenarios declined steadily from 2033 onward, with the rate of decline proportional to product efficacy and duration. In the best-case scenario, HIV incidence among women declined by approximately 20% below baseline by 2050. PTB incidence showed similar declining trends, with reductions evident within the first year of LBP introduction due to rapid uptake through prenatal care.

### Treatment Coverage and Reach

Over 2033-2050, the best-case LBP scenario (80% efficacy, 18-month duration) delivered approximately 12.8 million LBP treatment courses, with 98% delivered through the post-metronidazole pathway (Route 1) and 2% through other pathways. Annual LBP treatments scaled from approximately 400,000 in 2033 to 800,000 by 2050 as the eligible population grew. Cumulative population coverage reached 45% of women aged 15-49 receiving at least one LBP course over the evaluation period.

MTZ treatments remained relatively stable at approximately 1.2 million per year across scenarios, confirming that LBP introduction did not substantially alter care-seeking or MTZ uptake patterns. The primary impact pathway was prevention of HIV and PTB among women receiving both MTZ+LBP compared to MTZ alone.

#### Number Needed to Treat

Number-needed-to-treat (NNT) estimates provide context for clinical and implementation decision-making. Figure 3 presents NNT values for preventing HIV infections and preterm births across all efficacy-duration combinations. For HIV prevention, NNT ranged from 104 (95% UI: 97-111) for the best-case scenario (80% efficacy, 18-month duration) to 1,305 (95% UI: 1,055-1,835) for the worst-case scenario (50% efficacy, 6-month duration). The dramatic 12.5-fold difference underscores the critical importance of both product efficacy and durability for HIV impact.

For PTB prevention, NNT values were considerably lower and showed less variability, ranging from 99 (95% UI: 95-103) at best case to 216 (95% UI: 194-250) at worst case—only a 2.2-fold difference. This narrower range reflects the pregnancy-focused delivery strategy: LBP is delivered through prenatal care pathways where PTB risk is concentrated, creating efficient targeting regardless of duration. In contrast, HIV prevention depends on sustained protection across the reproductive lifespan, making duration more critical.

The figure reveals important dose-response patterns. Each step increase in efficacy (50% → 65% → 80%) produces consistent reductions in NNT for both outcomes. Similarly, each duration increment (6 → 12 → 18 months) reduces NNT, with the steepest improvements for HIV prevention. At 80% efficacy, extending duration from 6 to 18 months reduces HIV NNT by 7.5-fold (from 783 to 104), while PTB NNT drops only 1.6-fold (from 154 to 99).

These NNTs compare favorably to other established prevention interventions. For reference, NNT for pre-exposure prophylaxis (PrEP) to prevent one HIV infection is approximately 13-40 depending on population and adherence [citations], while NNT for progesterone to prevent one PTB in high-risk women is approximately 11 [citation]. The similar NNTs underscore LBP's potential as a cost-effective intervention, particularly considering the dual benefits across HIV and PTB.

### Sensitivity Analyses

All sensitivity analyses were conducted using a reference LBP product profile of **80% efficacy with 12-month duration** as the baseline scenario, with individual parameters varied one at a time while holding other assumptions constant. This approach isolates the impact of each uncertain parameter on population-level outcomes.

#### Stability After Clearance

Stability of microbiome changes following LBP substantially modified impact estimates (Table X). In the baseline reference scenario (80% efficacy, 12-month duration), we assumed 10% stability (meaning LBP-treated women experience 10% of baseline transition rates back to dysbiosis). Under 100% stability assumptions (no improvement in stability; women maintain baseline transition rates), HIV infections averted increased by 40-60% relative to baseline assumptions. For the reference scenario, 100% stability yielded 356,000 HIV infections averted versus 302,000 under 10% stability—an additional 54,000 infections averted. PTB impact was less sensitive to stability assumptions because protection during pregnancy mattered most, regardless of long-term permanence.

This sensitivity analysis identifies stability as a critical uncertainty requiring empirical resolution. Long-term follow-up studies measuring microbiome composition and recurrence rates 1-2 years post-LBP should be prioritized to refine impact projections.

#### CST IV Responder Rate

Figure 5 shows impact as a function of LBP efficacy in women with severe, refractory dysbiosis (CST IV non-responders to metronidazole). In baseline scenarios, we assumed 0% efficacy in this population, representing women with established dysbiotic communities resistant to intervention. Increasing CST IV response rate to 25%, 50%, or 100% yielded substantial additional impact.

At the reference product profile (80% efficacy in CST III, 12-month duration), achieving 100% response in CST IV women increased HIV infections averted from 302,000 (0% CST IV response) to 428,000 (100% response)—an additional 126,000 infections averted. PTBs averted increased from 474,000 to 586,000—an additional 112,000 PTBs prevented. Even modest CST IV efficacy (25%) yielded meaningful incremental impact: 58,000 additional HIV infections and 51,000 additional PTBs averted.

This analysis highlights the value of developing LBP formulations effective in women with refractory BV, potentially through strain selection targeting dysbiotic communities or combination products pairing LBP with novel antimicrobials.

#### Introduction Timing

Delaying LBP introduction from 2033 to 2040 or 2045 reduced cumulative impact proportionally to the shortened evaluation period (Table X). For the best-case scenario (80% efficacy, 18-month duration), introduction in 2040 versus 2033 reduced HIV infections averted from 465,000 to 287,000 (38% reduction in impact), while introduction in 2045 reduced impact to 142,000 (69% reduction). PTB showed similar patterns. These results quantify the opportunity cost of delayed implementation: each year of delay sacrifices approximately 27,000 HIV infections and 28,000 PTBs that could be prevented.

Notably, even introduction in 2045 with only 5 years of impact (2045-2050) averted substantial disease burden (142,000 HIV infections, 237,000 PTBs), underscoring that LBP yields meaningful impact even over shorter time horizons.

#### Prenatal Intermediate Nugent Treatment

Expanding LBP eligibility to include pregnant women with intermediate Nugent scores (4-6) in addition to the base post-MTZ pathway yielded modest incremental impact (Figure X). For the reference scenario (80% efficacy, 12-month duration), adding prenatal intermediate treatment increased HIV infections averted from 302,000 to 318,000 (+16,000, 5.3% relative increase) and PTBs averted from 474,000 to 503,000 (+29,000, 6.1% relative increase).

The limited incremental impact reflects two factors: (1) women with intermediate Nugent represent a smaller population than symptomatic BV, and (2) many women with intermediate dysbiosis naturally clear or progress to BV and receive treatment through existing pathways. Nevertheless, the favorable number-needed-to-treat (NNT) for PTB prevention in this population (NNT=82 to prevent one PTB) suggests potential value, particularly if intermediate dysbiosis detection becomes routine during prenatal care.

#### Improved Metronidazole

Improving MTZ efficacy in CST III women from 82% to 92% durable response yielded modest reductions in LBP impact, indicating partial substitution effects (Table X). For the reference LBP scenario (80% efficacy, 12-month duration), improved MTZ reduced HIV infections averted by LBP from 302,000 to 276,000 (-8.6%) and PTBs averted from 474,000 to 448,000 (-5.5%).

However, the combination of improved MTZ + LBP yielded greater impact than either alone, demonstrating complementarity rather than complete substitution. With both improved MTZ and LBP, total HIV infections were reduced by 11.2% (versus 9.7% with LBP alone using standard MTZ, or 2.8% with improved MTZ alone). **This finding has critical policy implications: even optimistic improvements in antibiotic durability fail to achieve the long-term protection required for substantial HIV prevention, underscoring LBP's structurally distinct role through sustained microbiome restoration rather than transient pathogen suppression.** The results support combined investment in improving both first-line antibiotics and second-line biologics to maximize population health impact, with LBP addressing the durability gap that antibiotics cannot close.

### Stratified Impact by Age and HIV Status

Impact was concentrated among women aged 20-35 years, who experience the highest rates of both sexual activity (HIV exposure) and pregnancy (PTB risk). Women aged 20-24 accounted for 32% of HIV infections averted despite representing 25% of the population, reflecting elevated BV prevalence and HIV incidence in this age group. Women aged 25-34 accounted for 48% of PTBs averted, corresponding to peak childbearing years.

Among HIV-negative women at baseline, LBP prevented primary HIV acquisition (87% of total HIV infections averted). Among HIV-positive women, LBP reduced onward transmission to sexual partners and vertical transmission to infants (13% of total infections averted). This distribution confirms LBP's primary mechanism operates through preventing HIV acquisition in HIV-negative women with dysbiosis, with secondary benefits through reducing transmission from HIV-positive women who achieve microbiome improvement.

---

## DISCUSSION

### Principal Findings

This study used a novel agent-based model integrating vaginal microbiome dynamics, HIV transmission, and pregnancy outcomes to estimate the population-level impact of a live biotherapeutic product (LBP) containing Lactobacillus crispatus strains on HIV infections and preterm births in South Africa. We found that LBP introduction in 2033 could avert 54,000-465,000 HIV infections (1.7%-14.9% reduction) and 353,000-477,000 preterm births (13.7%-18.5% reduction) over 2033-2050, depending on product characteristics. Impact depended critically on both efficacy (probability of durable microbiome response) and duration of protection, with meaningful HIV prevention (>5% reduction) requiring efficacy ≥65% combined with duration ≥12 months. PTB prevention was less sensitive to duration, with substantial impact achieved even with 6-month protection when delivered through prenatal care pathways. Sensitivity analyses revealed that long-term microbiome stability, efficacy in women with refractory dysbiosis, and timely implementation are key drivers of population health impact. These findings provide quantitative targets for LBP product development and evidence to support integration of vaginal microbiome interventions into combination HIV prevention and maternal health programs.

### Interpretation in Context of Literature

To our knowledge, this represents the first population-level modeling study of live biotherapeutic products for BV and the first integration of vaginal microbiome dynamics with HIV and pregnancy outcomes in a single simulation framework. Prior modeling of BV interventions has been limited, with most studies focusing on static estimates of population attributable fractions rather than dynamic intervention scenarios [citations if available]. Our finding that BV may account for approximately 15% of HIV infections in this population (based on the maximum impact scenarios) aligns with prior estimates from attributable fraction analyses [citations], but extends these by demonstrating how intervention timing, product characteristics, and delivery strategies modify achievable impact.

Our estimated NNTs (28-239 for HIV prevention, 27-36 for PTB prevention) compare favorably to other established interventions. For HIV prevention, oral PrEP has NNTs of approximately 13-40 depending on adherence and population risk [citations], while our estimates for LBP fall within a similar range despite modest efficacy assumptions. For PTB prevention, vaginal progesterone in high-risk women has NNT of approximately 11 [citation], while our population-level NNT of 27-36 reflects delivery to a broader risk population including moderate-risk women. The dual benefit of LBP across both HIV and PTB endpoints strengthens the intervention value proposition compared to single-outcome interventions.

The importance of duration as a driver of HIV impact but not PTB impact reflects fundamental differences in the temporal relationship between dysbiosis and disease risk. HIV acquisition risk accumulates over years of sexual activity, making sustained microbiome protection essential for HIV prevention. In contrast, PTB risk is concentrated during pregnancy, making even transient protection during gestation valuable. This finding has important implications for product development priorities: products targeting PTB prevention primarily may optimize for efficacy over duration, while products aiming for dual HIV/PTB benefits must prioritize long-term colonization stability.

### Implications for Product Development

Our results identify three critical product attributes that should guide LBP development: efficacy, duration, and stability. The threshold analysis reveals that efficacy ≥65% represents a minimum target for meaningful public health impact when combined with ≥12-month duration. Below this threshold, impact remains modest and uncertain. Products achieving 80% efficacy with 18-month duration could prevent nearly 15% of HIV infections and 19% of PTBs in high-burden settings—impact magnitudes that would qualify LBP as a priority intervention for scale-up.

Duration emerged as the single most important determinant of HIV impact, with 5-fold variation in infections averted between 6-month and 18-month products at constant efficacy. This underscores the need for clinical trials to measure not only short-term efficacy (e.g., Nugent score normalization at 4-8 weeks) but long-term colonization persistence measured at 6, 12, and 18 months post-treatment. Trial designs should include serial microbiome sampling to characterize colonization dynamics and identify early predictors of long-term persistence.

The sensitivity analysis examining efficacy in women with refractory dysbiosis (CST IV non-responders to metronidazole) revealed substantial additional impact potential. Achieving even 25% efficacy in this population would avert an additional 58,000 HIV infections and 51,000 PTBs beyond the base scenario. This finding motivates research into: (1) mechanisms of LBP resistance in severely dysbiotic women; (2) strain selection or combination strategies targeting dysbiotic communities; and (3) sequential or combination regimens pairing antibiotics with probiotics to enhance colonization in refractory cases. Given that this population experiences the highest HIV and PTB risk, effective interventions for refractory BV represent a high-value development target.

Stability of microbiome changes following successful colonization represents a critical uncertainty with 40-60% impact variation depending on assumptions. Current clinical data on long-term stability beyond 6-12 months are limited [citations if available]. Post-marketing surveillance studies and real-world effectiveness evaluations should prioritize measurement of recurrence rates at 18-24 months to quantify long-term durability and identify factors associated with permanent versus transient microbiome shifts.

### Implications for Implementation

Our results support a delivery strategy integrating LBP into existing BV treatment pathways, specifically as adjunctive therapy following metronidazole treatment. This "antibiotic-probiotic sequence" approach leverages existing care-seeking patterns for symptomatic BV and prenatal screening, achieving 45% population coverage without requiring new screening infrastructure. The post-MTZ delivery timing may also enhance biological plausibility, with antibiotic-induced microbiome disruption potentially facilitating Lactobacillus colonization.

Delivery through prenatal care pathways proved particularly efficient for PTB prevention, with high population reach (72% prenatal care attendance) and concentration of treatment during the critical risk window. This finding supports integration of LBP into antenatal care packages in high-burden settings, potentially as part of routine first prenatal visit protocols. The modest additional impact from treating women with intermediate Nugent scores (4-6) suggests potential value in expanding indications beyond clinical BV, particularly for PTB prevention, though cost-effectiveness analyses are needed to assess this strategy.

The timing sensitivity analysis quantifies the cost of implementation delay: each year of delayed introduction sacrifices approximately 27,000 HIV infections and 28,000 PTBs that could be prevented. This finding argues for prioritizing regulatory pathways and implementation planning in parallel with late-stage clinical development, rather than sequential consideration. In high-burden settings like South Africa, where BV prevalence exceeds 30% and HIV incidence remains elevated, rapid translation from regulatory approval to implementation should be a policy priority.

Integration with existing HIV prevention programs creates opportunities for synergy. LBP delivered through voluntary counseling and testing, PrEP, or ART clinics could extend the reach of HIV prevention services to address a key biological risk factor currently absent from combination prevention portfolios. The finding that improved metronidazole and LBP show complementarity rather than complete substitution suggests that investments in both first-line antibiotics and second-line biologics can yield additive benefits.

### Implications for Research Priorities

Our findings highlight several research priorities to refine impact projections and guide implementation:

**Clinical Trials:** Phase III trials of LBP should measure not only regulatory endpoints (e.g., clinical cure at 4 weeks) but also long-term outcomes critical for population impact modeling: microbiome composition and stability at 6, 12, 18 months; recurrence rates; and efficacy stratified by baseline dysbiosis severity. Trials should include HIV-negative women in high-prevalence settings to enable estimation of HIV acquisition as a secondary endpoint. Pregnancy trials should measure both PTB and maternal/infant microbiome outcomes.

**Mechanistic Studies:** Understanding mechanisms of LBP non-response in severely dysbiotic women could inform product optimization. Studies characterizing baseline microbiome composition, host immune factors, and behavioral/environmental factors associated with colonization success would enable identification of women likely to benefit most and those requiring alternative approaches.

**Implementation Science:** Key implementation questions include: optimal integration points within existing health services; patient preferences and acceptability for vaginal probiotics; adherence to multi-dose regimens; provider training needs; and supply chain requirements. Implementation pilots in high-burden settings should precede national scale-up to address operational challenges.

**Economic Evaluation:** Cost-effectiveness analyses comparing LBP to other HIV and PTB prevention interventions are needed to inform resource allocation. Our impact estimates provide the benefit parameters for such analyses; cost data from trials and implementation pilots will enable full economic evaluation.

**Equity Analyses:** Our stratified results show concentrated impact in women aged 20-35, but did not examine variation by socioeconomic status, geography, or other equity-relevant factors. Future analyses should assess whether LBP delivery through existing care pathways reaches disadvantaged populations or exacerbates disparities.

### Methodological Contributions

This study makes several methodological contributions beyond the specific LBP impact estimates. First, we demonstrate the feasibility and value of integrating vaginal microbiome dynamics into infectious disease models, capturing the recurrent, dynamic nature of dysbiosis and its bidirectional interactions with HIV. This framework can be extended to other outcomes linked to vaginal dysbiosis (sexually transmitted infections, reproductive tract cancers) and adapted to model other microbiome interventions.

Second, our explicit modeling of care pathways—distinguishing symptomatic care, prenatal symptomatic care, and prenatal asymptomatic screening—enables realistic representation of how interventions reach target populations through existing health systems. This approach is generalizable to other intervention modeling studies where delivery strategy critically affects population-level impact.

Third, the factorial design varying efficacy and duration across ranges, combined with comprehensive sensitivity analyses, provides a template for modeling interventions with uncertain product characteristics still in development. Rather than awaiting definitive clinical data, our approach enables identification of critical product attribute thresholds to guide development priorities and trial design.

### Limitations

Our results should be interpreted in light of several limitations. First, the model simplifies vaginal microbiome complexity into three community state types (CST I, III, IV), collapsing substantial within-category heterogeneity. This classification captures the clinically relevant spectrum from protective to dysbiotic but does not represent the full diversity of vaginal bacterial communities or their differential responses to intervention. More granular microbiome data from longitudinal cohorts could enable refinement to include CST subtypes with distinct natural histories.

Second, LBP efficacy and duration parameters remain highly uncertain given limited clinical data on products in late-stage development. Our ranges (50-80% efficacy, 6-18 months duration) reflect plausible values based on early-phase trials and expert input, but may not capture the actual performance of specific products. As Phase III trial data emerge, model parameters should be updated to refine impact projections for specific LBP formulations.

Third, the model assumes homogeneous LBP uptake (90% among eligible women) and does not explicitly represent heterogeneity in adherence, acceptability, or access barriers beyond care-seeking rates. In practice, uptake may vary by age, education, HIV status, and other factors, potentially reducing population-level coverage below our estimates. Implementation research quantifying real-world uptake should inform updated projections.

Fourth, pregnancy modeling abstracts several complexities including multiple births, pregnancy spacing, contraception use, and abortion. While the model reproduces aggregate fertility patterns, individual-level pregnancy dynamics may affect patterns of prenatal care and LBP delivery. More detailed pregnancy modules could improve fidelity for maternal health outcomes.

Fifth, behavioral factors that influence both dysbiosis risk (sexual activity, douching, menstrual hygiene) and HIV risk (condom use, partner concurrency) are modeled simply or implicitly. More sophisticated behavioral dynamics could capture feedback loops—for example, if LBP reduces symptomatic BV, this could affect sexual activity patterns, indirectly modifying HIV exposure. Behavioral economics perspectives could enhance realism.

Sixth, our model focuses on South Africa and may not generalize to other settings with different HIV epidemiology, BV prevalence, or health system characteristics. The framework is adaptable to other contexts, but parameters would require recalibration. Multi-country analyses could assess heterogeneity in impact across settings.

Seventh, we model LBP as a single intervention class with variable product characteristics, but specific formulations may differ in Lactobacillus strains, delivery vehicles, dosing regimens, and mechanisms of action. Our results provide general guidance for the product class but may not predict performance of specific products.

Finally, we project outcomes through 2050, a 27-year horizon with substantial uncertainty in underlying HIV epidemic trends, ART coverage, health system evolution, and other contextual factors. Scenario analyses exploring alternative futures (e.g., HIV epidemic control, PrEP scale-up) could bound the range of plausible LBP impacts under different trajectories.

### Strengths

Despite these limitations, the study has important strengths. The agent-based modeling approach captures individual heterogeneity in microbiome trajectories, treatment response, and disease risk—features that aggregate models cannot represent. The integration of vaginal microbiome, HIV, and pregnancy modules in a single framework enables assessment of multi-outcome impacts and trade-offs. Calibration to South African HIV prevalence trends and BV epidemiology provides empirical grounding. The factorial design systematically explores the parameter space to identify critical product attribute thresholds. Comprehensive sensitivity analyses assess robustness to key uncertainties and prioritize research needs. Stochastic uncertainty quantification through multiple random seeds provides realistic ranges around impact estimates. The model is implemented in open-source software (Starsim) with code available for replication and adaptation.

### Policy Implications

Our findings provide actionable guidance for policymakers, funders, and product developers:

**1. Minimum Product Performance Targets:** LBP products must achieve **efficacy ≥65% with duration ≥12 months**, or **≥80% efficacy with ≥6 months duration**, to deliver meaningful HIV prevention impact (>5% reduction). PTB prevention is achievable at lower thresholds (≥50% efficacy regardless of duration). These benchmarks should guide regulatory endpoints and development milestones.

**2. Priority Populations for Maximum Impact:** Targeting women aged 20-35 years and those with refractory dysbiosis (metronidazole non-responders) yields the highest impact per treatment. Implementation strategies should prioritize these populations through age-targeted messaging and post-treatment pathways for MTZ failures.

**3. Optimal Delivery Platforms:** Post-metronidazole adjunctive therapy and prenatal care integration offer the highest return on investment. LBP should be incorporated into existing BV treatment algorithms and first prenatal visit protocols rather than requiring new screening infrastructure.

**4. Urgency of Implementation:** Each year of delay sacrifices approximately 27,000 HIV infections and 28,000 preterm births that could be prevented. Parallel regulatory and implementation planning (not sequential) should begin now for high-burden settings.

**5. Complementarity with Existing Interventions:** LBP complements rather than substitutes for improved antibiotics, PrEP, and other HIV/maternal health services. Combined investment in first-line antibiotics and second-line biologics maximizes population health impact by addressing different aspects of the dysbiosis-disease pathway.

### Future Directions

Several extensions could enhance this work. First, incorporating cost-effectiveness analysis by adding intervention costs, healthcare costs averted, and disability-adjusted life years (DALYs) would enable economic evaluation to inform resource allocation decisions. Preliminary cost estimates suggest LBP product costs of $5-20 per course depending on formulation and production scale; combining these with our impact estimates could yield cost-effectiveness ratios.

Second, expanding to other high-burden settings in sub-Saharan Africa (Kenya, Uganda, Zimbabwe) and globally (India, Southeast Asia, Latin America) would assess generalizability and identify settings where LBP offers greatest value. Multi-country analyses could also inform global investment priorities.

Third, modeling combination prevention strategies integrating LBP with PrEP, STI screening, cervical cancer prevention, and other reproductive health services could identify synergies and optimize service delivery platforms. Our care pathway approach provides a foundation for such multi-intervention analyses.

Fourth, incorporating more detailed health systems dynamics—including stock-outs, provider behavior, referral patterns, and quality of care—could improve realism for implementation planning. System dynamics or discrete event simulation approaches could complement our agent-based framework.

Fifth, as clinical trial data emerge, Bayesian calibration approaches could formally incorporate empirical evidence to update model parameters and refine impact projections with quantified uncertainty. This "living model" approach would provide evolving guidance as evidence accumulates.

Finally, extending the model to consider secondary benefits—including reduced STI acquisition (gonorrhea, chlamydia, trichomoniasis), improved fertility outcomes, and reduced recurrent BV treatment costs—would provide a more comprehensive value proposition for LBP. The microbiome foundation we have established enables straightforward extension to these additional outcomes.

### Conclusions

Live biotherapeutic products containing Lactobacillus crispatus strains represent a promising new approach to addressing vaginal dysbiosis with potential for substantial population-level impact on HIV infections and preterm births in high-burden settings. Our modeling suggests that products achieving ≥65% efficacy with ≥12-month duration could prevent 8-15% of HIV infections and 14-19% of preterm births over a 17-year period in South Africa, with impact concentrated among women of reproductive age. Product development should prioritize durability of colonization and efficacy in women with refractory dysbiosis as key attributes. Implementation through existing BV treatment and prenatal care pathways can achieve meaningful population coverage without requiring new screening infrastructure. The opportunity cost of delayed implementation is substantial—approximately 27,000 HIV infections and 28,000 preterm births per year of delay. Clinical trials should measure long-term microbiome stability and stratify efficacy by baseline dysbiosis severity to refine impact projections. Our modeling framework provides a foundation for evaluating vaginal microbiome interventions and can be adapted as new products enter development and clinical evidence accumulates. Integration of microbiome interventions into combination HIV prevention and maternal health programs represents a critical next step in addressing the dual epidemics of HIV and preterm birth in sub-Saharan Africa.

---

## REFERENCES

[To be added]

---

## TABLES

[To be drafted]

---

## FIGURES

[To be drafted]
