# Explorer build and publish scripts

Copied **verbatim** (first commit of this directory) on 22 Nov 2026 from the old scratchpad
`/tmp/claude-1002/-home-tabel-Projects/3ebf2758-521a-5bd2-af15-1951bd5c13b4/scratchpad/` so that the viewer is versioned.
Files: `panel_all.sh`, `panel_refresh.sh`, `panel_refresh2.sh`, `panel_refresh_old20.sh`, `panel_manifest.py`, `pubsplit.sh`,
`patch_envbuild.py`, `core.py`, `fixr.py`, `page_check.js`, `panel_index_v80.html` (the explorer page; later versions are new files).

The scripts still contain absolute paths into that scratchpad (`S=/tmp/claude-1002/...`); they were not made relocatable.
`panel_index_v81.html` (M1) adds the CONVDIAG convection panel group, see `docs/POPIII_CONVECTION.md`. Nothing here publishes by itself.
`panel_index_v83.html` = v82 + the v81 convection group on the current `cv_*` field list (∇ vs ∇_ad/∇_L, N², F_c/F_tot, TDC w, P_t/P, D_mix, sup, Re Γ₁,b and its ω→0/∞ limits, ωτ_max, timescales, gas-energy row, layer-history cards) and a Kippenhahn overlay of TDC zones (F_c/F_tot > 0.5 or w > 0). Each panel is shown only if the frame has one of its fields; the whole group is hidden for runs without `cv_*` fields. All v82 views are unchanged. Fields dropped in Stage 2 (`cv_hs_w`, `cv_w_tau`, `cv_w_inf`, `cv_w_th`, `cv_nad_used`) are not used.
