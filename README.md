# mshuntov.github.io

Personal site of Marko Shuntov — postdoctoral researcher at the Cosmic Dawn Center (DAWN), Niels Bohr Institute.

Static HTML — no build step. Served by GitHub Pages from the `main` branch.

- `index.html` — main site
- `galaxy-halo.html` — interactive scroll-driven essay on the galaxy–halo connection
- `hod-sandbox.html` — interactive HOD sandbox (mock built in a Web Worker, live ξ(r))
- `js/` — shared ES modules: `field.js` (WebGL2 slab renderer), `halomodel.js` (Tinker+08/+10 halo model, NFW, Zheng+07 HOD), `plot.js` (canvas plots), `hod-worker.js`
- `data/` — products of a 320³-particle, 160 h⁻¹ Mpc particle-mesh run (Planck 2018): particle subsample in a 20 h⁻¹ Mpc slab at 10 snapshots, FoF halo catalogues, P_lin(k), ξ_mm(r); plus the COSMOS-Web SHMR from Shuntov et al. 2025
- `images/` — portrait and favicons

The pages load ES modules and binary data with `fetch`, so preview them through a local server (`python3 -m http.server`) rather than `file://`.
- `.nojekyll` — disables GitHub Pages' Jekyll processing
