# Research record

The selected [timestamped technical excerpts](actions.jsonl) include exploratory calculations, proof drafts, checks and revisions. Unrelated work and private session details are omitted.

1. We looked for annual parallax and unresolved binary astrometry in Physics Commons, then searched OpenAlex for parallax bias and two-frequency approximation. We checked Butkevich's circular correlation formula and Penoyre, Belokurov and Evans on parallax bias in the original papers linked in Section 8. Our search has limited coverage. We did not find the proposed optimization between two free binary fits.
2. Numerical tests first suggested coalescing offsets. Opposite offsets near ±4.6 beat this candidate when d is near 4. A search over two variables and a separate grid led to the two alternatives in (1). The exploratory searches use floating point and finite ranges. Only the interval bounds in Section 6 certify intermediate exclusions.
3. Ordinary averaging would require control of leakage from arbitrarily large orbital signals. We used opposite phase modulations of a full-period box, then checked nonnegativity, the double zero for proper motion and orthogonality at the two annual frequencies. Direct integration independently tests five orbital frequencies, including both band edges and exact resonance.
4. We computed the narrow-exclusion Gram determinant and expanded both competitors. The wide-exclusion proof uses a different separation bound and a strict derivative near the diagonal. Neither proof supplies explicit transition thresholds.
5. In the intermediate regime, independent cosine least squares and the certified interval calculation agree on the peak. Explicit checks require the stated lower and upper peak bounds. All uncertain divisions are subdivided. Two incorrect sector bounds are rejected. The separate one-variable checker rejects an incorrect uniform bound, three nonviolations and three invalid inputs. No sample verifies the full conjecture.
6. The stationarity equations exclude closely spaced distinct interior maximizers. Pairs with an offset on the exclusion boundary still need a uniform comparison, as do the remaining interior possibilities.

OpenAI Codex (gpt-6.3-astra high) assisted with research, derivations, programming, cross-checks and writing. Both proposers contributed equally.
