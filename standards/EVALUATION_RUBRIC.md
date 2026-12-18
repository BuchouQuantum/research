# Evaluation Rubric & Independent Multi-Model Review Protocol

This document defines the public scientific evaluation framework used in `BuchouQuantum/research` across **physics**, **quantum computing**, **quantum information**, **quantum error correction (QEC)**, **mathematical physics**, **high-energy theory**, and **pure mathematics**.

> **Core Principle:** Mathematical correctness, novelty, and scientific value are judged **independently** and never cross-subsidize one another. Value scores calibrate substantive intellectual contribution rather than manuscript length, technical complexity, or formalism style.

---

## 1. Two Complementary Calibration Rulers

To prevent both hype inflation and unfair penalization of solid contemporary research, evaluation uses two complementary rulers:

1. **Five-Tier Historical Contribution Scale (Tiers S / A / B / C / D; 0–8 points):** Anchors the order of magnitude of a result against field-defining milestones.
2. **Real-World Journal Benchmark Table ([`JOURNAL_BENCHMARKS.md`](JOURNAL_BENCHMARKS.md)):** Calibrates contemporary top-journal acceptance standards across major physics, quantum information, mathematical physics, and mathematics venues.

---

## 2. Four-Dimensional Quantitative Rubric (0–8 Points)

Each independent reviewer assigns an integer score in `{0, 1, 2}` on each of the four dimensions below, yielding a total score out of **8**:

| Dimension | 0 Points | 1 Point | 2 Points |
| :--- | :--- | :--- | :--- |
| **1. Result Increment (Novelty & Net Advance)** | **Confirmed zero net increment** (already covered by prior results or mere repackaging). | Tightens constants/hypotheses locally, or extends a known theorem to an important special family. | Alters feasibility, asymptotic scaling, or fundamental trade-off laws; or establishes a genuinely new no-go theorem, construction, or structural theorem. |
| **2. Problem Significance** | Isolated contrived example with no clear external or disciplinary motivation. | Concrete technical bottleneck or well-motivated open question within a subfield. | Cross-disciplinary core problem, or a widely recognized major open barrier / architectural bottleneck within a central field. |
| **3. Scope & Generality** | Holds only under fragile fine-tuning with no transferable method. | Applies to a clear, representative family of models, codes, or noise channels; or yields a locally transferable technique on a canonical object. | Universal mechanism or bound independent of microscopic realization across models/dimensions; or a proved transferable structural engine on a canonical class. |
| **4. New Scientific or Mathematical Consequences** | No independent corollary, operational consequence, or structural implication beyond the headline statement. | Yields one concrete new physical prediction, algorithmic/protocol implication, or distinct mathematical consequence. | Yields multiple independent consequences, or one decisive consequence (e.g., resolving a major conjecture, shifting a fundamental complexity/physics boundary, or creating a cross-branch engine; the headline claim is not double-counted). |

### Scoring Discipline & Anti-Inflation Rules

- **Zero-Increment Veto:** If confirmed `Result Increment = 0`, the total score is **0 (Tier D)**.
- **No Bonus for Irrelevant Proxies:** Never award extra value points for proof length, algebraic intricacy, heavy computation, or the mere presence of a Lean 4 formalization.
- **No Penalty for Established Tools:** Using existing mature mathematical machinery carries **zero deduction**—only the net advance of the conclusion counts.

---

## 3. Five-Tier Historical Contribution Scale (Macro Anchors)

Tiers reflect contribution magnitude **at the time of publication**. Tier **D** is reserved strictly for confirmed zero net increment; unresolved mathematical defects are tracked separately under correctness audits rather than conflated with Tier D.

| Tier | Definition | Physics / Mathematical Physics | Quantum Computing | Quantum Information | Quantum Error Correction (QEC) |
| :--- | :--- | :--- | :--- | :--- | :--- |
| **S (8)** | Opens a new paradigm or resolves a landmark foundational problem | Bell (1964) Bell inequality; Bhatt & Scholze (2022, *Ann. Math.*) prismatic cohomology | Shor (1994) quantum factoring | Bennett et al. (1993) quantum teleportation | Shor (1995) 9-qubit code; Kitaev (2003) toric code |
| **A (6–7)** | Substantially shifts capability boundaries or resolves a recognized major bottleneck | CHSH (1969); Hastings (2007) 1D area law; Brown & Schnetz (2012, *Duke*) $\phi^4$ K3 periods | Grover (1996); Aharonov & Ben-Or (1997) threshold theorem | Schumacher (1995) quantum compression | Panteleev & Kalachev (2022) asymptotically good qLDPC; Bravyi & Terhal (2009) local code bounds |
| **B (4–5)** | Resolves an important problem class with clear new bounds or general constructions | Cirel'son (1980) quantum correlation bound; Brown & Dupont (2021, *CMP*) | Zalka (1999) search optimality | Wootters (1998) two-qubit entanglement of formation | Knill & Laflamme (1997) QEC conditions; Eastin & Knill (2009) transversal gate no-go |
| **C (1–3)** | Localized sharpening, special-case construction, or quantitative overhead refinement | Eberhard (1993) detection efficiency bound | Long (2001) exact quantum search | Bennett et al. (1996) purification recurrence | Fowler et al. (2012) surface-code overhead analysis |
| **D (0)** | **Confirmed zero net increment:** recomputation of known results, trivial corollary, or fully subsumed | Classical CHSH bound 2 | Re-deriving known query lower bound | Re-deriving Peres (1996) PPT necessity | Re-checking distance 3 of Shor's code |

---

## 4. Recommended Multi-Model Independent Blind Review Protocol

Including an independent AI review summary (`review/REVIEW_SUMMARY.md`) is **recommended (optional)** at the repository level and is standard practice for flagship reports in this repository.

- **Recommended Panel Composition:** **6 independent blind reviewers** drawn from two distinct frontier model families—**3× Gemini 4 Neon** (`Neon-1`, `Neon-2`, `Neon-3`) and **3× OpenAI Codex Astra (`gpt-6.3-astra`)** (`Codex-1`, `Codex-2`, `Codex-3`).
  - Smaller or alternative review panels (e.g., 3 independent Codex reviewers, or 3 independent Neon reviewers) are also permitted as long as the exact panel size, model versions, and audit scope are transparently disclosed.
- **Blind Isolation:** Reviewers evaluate the manuscript independently in parallel without access to one another's scores or critiques.
- **Cross-Model Focus Pairing (Recommended for 6-Reviewer Panels):**
  1. *Group 1 (Neon-1 + Codex-1):* Line-by-line proof verification, quantifiers, edge cases, counterexample search, and independent verification-script execution.
  2. *Group 2 (Neon-2 + Codex-2):* Physical assumptions, asymptotic limits, QEC/complexity boundary conditions, and operational scope.
  3. *Group 3 (Neon-3 + Codex-3):* Prior-work comparison, novelty audit, and calibration against [`JOURNAL_BENCHMARKS.md`](JOURNAL_BENCHMARKS.md).
- **Disagreement Preservation:** Report every reviewer's individual dimension breakdown and total score, together with per-family medians/ranges (when multi-family) and overall median/range. When substantial spread occurs (overall range $\ge 2$ or inter-family median gap $\ge 1.5$), preserve and summarize the differing perspectives rather than masking them behind a single unweighted mean.

---

## 5. External Premise Policy & Single-Score Reporting

Reports in this repository follow transparent premise accounting:

1. **Peer-Reviewed Literature (Standard Premises):** Standard peer-reviewed theorems and published results require accurate citation, theorem numbering, and hypothesis verification, with no score penalty.
2. **Reports Without External Unrefereed Premises:** Declare `Premise Basis: None` in `review/REVIEW_SUMMARY.md` and `README.md`.
3. **Reports Building on Public OpenAI Mathematical Preprints:**
   - When a manuscript relies on publicly released mathematical results from OpenAI (e.g., `github.com/openai/math`), the `Premise Basis` field **must specify the exact preprint title, source repository/version (date or commit SHA), and exact theorem/proposition identifiers**.
   - **Single-Score Display:** For such reports, the published evaluation table reports **only the single score evaluated under accepting those explicitly cited OpenAI public theorems as valid external premises** (no dual-track split scores in public summaries).
   - Inside the manuscript itself (`paper/main.tex` and optional `summary/summary.tex`), the exact logical dependency on each cited external theorem must still be stated transparently so readers can track which claims are self-contained and which invoke the cited external theorem.

---

## 6. Public Review Hygiene Boundaries

Public review records (`review/REVIEW_SUMMARY.md`) are curated audit summaries intended for external scientific readers. They **must not** contain:
- Internal workflow identifiers, ticket IDs, draft-iteration logs, or private repository paths;
- Unannounced follow-up research ideas or private future-paper plans;
- Internal journal-submission tactics or confidential communications.
