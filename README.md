# Zhongze Li — Academic Homepage

Personal academic website for Zhongze Li, PhD student in the Department of Electrical Engineering at Tsinghua University.

## Research focus

1. Multi-timescale modeling and robust stability for converter-dominated power systems.
2. Compositional and distributed stability analysis based on local device/network information.

3. Current Limit and Transient Stability, including nonlinear and hybrid converter dynamics.

Related interests include reproducible scientific computing and human-guided AI-assisted research.

## Maintenance

- `index.html`: biography, research interests, news, selected publications, software, teaching, and awards.
- `research.html`: three research themes and research map.
- `projects.html`: selected research projects and author-manuscript figures.
- `notes.html`: introductory technical notes linked to public research.
- `assets/figures/emt-rms/`: original vector illustrations from the EMT–RMS author manuscript.
- `publications.html`: publication list with journal DOI and preprint links where available.
- `assets/css/main.css`: shared local stylesheet.
- `files/`: downloadable CV.

Keep publication status and links synchronized between both pages. Link only public research code and avoid publishing unpublished results or private repository details.

## Deployment

This repository is published through GitHub Pages at https://lizzz766.github.io/.

The site intentionally uses plain static HTML with no external fonts, JavaScript frameworks, analytics, or CDN dependencies to reduce loading failures on constrained networks.

## Three-GFM interactive laboratory

The EMT–RMS project page contains a browser-only numerical demonstrator. `assets/js/emt-core.js` reconstructs the 40-state averaged EMT model and 16-state dynamic-network IILT model, computes small-signal time responses and frequency-domain bounds; `emt-worker.js` runs numerical tasks in a separate worker; `emt-lab.js` only handles UI. `emt-weights.js` contains the 12 frozen rational coefficients exported on 2026-09-19 (source blob d886e0912853e4fab5e382cc8648bbf796477afc). The default case uses the repository's spreadsheet parameters, equilibrium, 0.5 admittance-base scaling and 1.5 power convention; manuscript parameter discrepancies are documented on the page. The analytic diagonal weight is an optional alternative. The upper bound uses positive diagonal scaling and an induced matrix norm bound, with a single-channel lower-bound witness, not MATLAB mussv. The scan and trajectories are exploratory, not a continuous-frequency robust-stability proof. No external code, network API, training or holdout data are included.

Independent reconstruction checks: default equilibrium residual below 1e-10; electromechanical EMT poles +0.225222 ± j33.510234, IILT −0.160096 ± j33.534342; at t=8 s for the stated initial condition EMT frequency deviations approximately [-0.09376665, 0.02620544, 0.07208388] Hz, IILT [-0.00273079, 0.00074240, 0.00206389] Hz. The near-axis 314 rad/s shunt modes are not hidden by a global stability claim.
