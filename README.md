# PC-90304 | Shadow tomography with few deviations from predictions

[Problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/2939) · [Paper](proof.pdf) · [Proof and references](submission/proof.md) · [Checks](submission/check.py) · [Output](check_output.txt) · [Research log](log.md)

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal contributions (50% each) for supervision and computational resources. OpenAI Codex (gpt-6.3-astra xhigh) assisted with research, proof, code, checks and writing.

**Partial result.** Write $L=\ln(2M)$. If at most $s$ true expectations deviate from supplied baselines by more than $\varepsilon/32$, a list-dependent collective measurement uses
$O(\varepsilon^{-2}L[1+\ln(1+s/L^2)])$ copies for simultaneous accuracy at constant confidence. The deviating indices are unknown. The requested order follows for $s=O(L^2)$. There is also an adaptive $O(\varepsilon^{-2}(L+\sqrt{s}))$ strategy under the path condition and a variance-sensitive extension.

The proof changes the response of a compact-noise measurement and uses a bounded excitation potential. It then combines the residual bound with prior-dependent screening and finite minimax. Examples include anticommuting lists at the precisions of §7 and effects with bounded total mass. We do not remove the extra logarithm for arbitrary lists.

## Reproduction

The problem requires expert review. No official checking program is assigned. For independent finite diagnostics with Python 3.12.3 and NumPy 2.5.5 use assertions. To regenerate the paper use Pandoc and TeX Live with newtx and sourcesanspro.

~~~sh
OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -IB submission/check.py
pandoc submission/proof.md -o proof.pdf -H style.tex -V geometry:margin=20mm -V papersize:a4 -V fontsize=11pt -V fontfamily:newtxtext -V colorlinks=true
~~~

The diagnostics check the kernel by quadrature, operator formulas by direct matrices and screening parameters by integer comparisons. The small symmetric-sector tests use free cutoffs to check local inequalities, not the very large sample constants in Lemma 3. They neither simulate the minimax construction nor establish an asymptotic rate. The [separate proposal suite](https://github.com/QingyunQian/OpenProblemHunter/blob/50ffd7acec190a02f4d8d46ae61e3d440b2b9e3d/proposals/shadow-tomography-dimension-free-copies/verify.py) runs without arguments.

[Selected technical events](trace/actions.jsonl) include UTC timestamps, literature searches, exploratory steps, drafts, code and diagnostics. Descriptions are edited and outputs excerpted. Private information and unrelated work are omitted. Empty output indicates no retained text. The paper supersedes the drafts.

Text and data: [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Code: [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0).
