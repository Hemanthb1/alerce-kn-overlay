# ALeRCE AT2017gfo Kilonova Overlay

A browser userscript that draws a fitted AT2017gfo (GW170817 kilonova) template directly on the light-curve plot of an [ALeRCE](https://alerce.online) ZTF object page. It also gives you a queue for vetting a list of candidates.

- **Script:** [`userscript/alerce_at2017gfo_overlay.user.js`](userscript/alerce_at2017gfo_overlay.user.js)
- **Offline version:** [`python/kn_overlay.py`](python/kn_overlay.py)
- **Runs on:** `https://alerce.online/*`
- **Needs:** Violentmonkey or Tampermonkey

---

## 1. Installation

1. Install **Violentmonkey** (Firefox, Chrome, Edge) or **Tampermonkey** (recommended on recent Chrome).
2. **Chrome-based browsers only:** go to `chrome://extensions`, click **Details** under the extension, then:
   - turn on **Allow User Scripts**. If your browser doesn't have that toggle, turn on **Developer mode** instead.
   - set **Site access** to **On all sites**.
3. **Quick install:** open `userscript/alerce_at2017gfo_overlay.user.js` on GitHub and click **Raw**; Violentmonkey/Tampermonkey will offer to install it, and can update it from the repo later.

   **Manual install:** click the extension icon, then **+** and **Create a new script**. Delete the template text, paste in the whole contents of `alerce_at2017gfo_overlay.user.js`, and save with **Ctrl+S** (**Cmd+S** on Mac).
4. Open an object page, e.g. `https://alerce.online/object/ZTF18aahfkwu`. Once the light curve has loaded, the control panel appears in the bottom-right corner.

### Troubleshooting

| Symptom | Cause / fix |
|---|---|
| "Violentmonkey cannot run userscripts in this page" | You clicked the icon on a browser page (new tab, settings, extension store). Open alerce.online first. |
| Still blocked on Chrome | Grant site access and Allow User Scripts (step 2), or switch to Tampermonkey. On a managed computer, check `chrome://policy`. |
| Panel stays on "Waiting for light curve…" | ALeRCE may have changed its plot markup. Press F12, open the Console, reload, and check for errors. |
| No extension available | Paste the script into the DevTools console on an object page. It only lasts until the page reloads. |

---

## 2. Using the overlay

### What is drawn
- **Dashed g and r curves:** the AT2017gfo template, shifted by the fitted merger time *t₀* and offset *μ*. They use ALeRCE's own band colours.
- **Dotted vertical line:** the fitted merger time (`KN t0`).

### Control panel

| Control | Action |
|---|---|
| **Hide / Show** (key `k`) | Toggle the overlay. |
| **–** | Collapse the panel. |
| **Merger slider** | Days between the merger and the anchor detection (0.2–10 d). |
| **Offset μ slider** | Vertical shift (28–42 mag). |
| **Auto-fit** | Re-run the least-squares fit from the current anchor. |
| **Anchor: 1st det** | Move the anchor back to the first detection and re-fit. |
| **Shift-click a detection** | Set that detection as the anchor and re-fit. Useful for objects with long histories. |
| **Zoom KN / Zoom all** | Zoom the x-axis to the kilonova window, or back to the full light curve. |

### Readout
- **χ²/dof** of the fit (from *Best fit*, or *Manual* after you move a slider) and the number of points used.
- **μ and D_eff:** the fitted offset as an effective distance modulus, and the distance it implies.
- **Detections outside KN window:** detections before *t₀* or more than 15 days after the anchor. A kilonova should have none.
- **Non-detections that contradict template:** upper limits that the fitted template says should have been detections (by more than 0.3 mag).

### Vetting queue
1. Open an ALeRCE search URL with many `oid=` parameters once. The script stores the oids as a queue in `localStorage`.
2. On each object page:
   - **◀ Prev / Next ▶** (keys `[` and `]`) move through the queue.
   - **Keep / Reject** save a verdict with the current fit numbers and go to the next object.
   - **CSV** downloads `kn_overlay_verdicts.csv` with these columns: `oid, verdict, dt_days, mu, D_eff_Mpc, chi2_red, n_fit, n_outside, n_nondet_conflicts`.

Verdicts are kept in this browser's local storage only. Clearing site data deletes them, so export the CSV regularly.

---

## 3. Plot modes

| ALeRCE view | Overlay | Notes |
|---|---|---|
| **Difference Magnitude** | ✅ | Recommended. The plotted flux is the transient alone, so it compares directly to the template. Negative subtractions (`isdiffpos = −1`) are excluded. |
| **Apparent Magnitude** | ✅ | Includes the reference source's light (see §5). The decline levels off at the host brightness, χ² gets worse, and `D_eff` comes out too close. Upper limits aren't plotted, so the non-detection count is always 0. Use this view to look, not to decide. |
| **Folded** | ❌ | Phase axis; not meaningful for a transient. |
| **Flux toggle on** | ❌ | The template is in magnitudes. |

Switching view triggers a fresh fit.

---

## 4. How the fit works

### Template
The template gives approximate g and r AB magnitudes from 0.5 to 10.5 days after the merger. They were read off the Villar et al. (2017) compiled light curve and converted to absolute magnitudes:

$$M_\lambda(t) = m_\lambda(t) - \mu_{\rm GFO} - A_\lambda,\qquad \mu_{\rm GFO}=33.05\ (40.7\ {\rm Mpc}),\ A_g=0.38,\ A_r=0.26$$

Between those days the template is interpolated linearly; outside them it is extended linearly.

> ⚠️ The template points are hand-read approximations, fine for screening. For quantitative work, replace the `APP` arrays at the top of the script with properly binned published photometry (e.g. Villar et al. 2017 or the Kilonova Catalog).

### Model

$$m_{\rm model}(t,\lambda) = M_\lambda(t - t_0) + \mu$$

### Fit
- **Data used:** g and r detections from the anchor to 10 days after it (`FIT_WINDOW`).
- **Grid search over t₀:** the merger is placed between 0.5 and 7.0 days before the anchor, in steps of 0.05 days.
- **μ:** at each t₀, μ is solved directly as the weighted mean residual, with weights

$$w_i = \frac{1}{\sigma_i^2 + \sigma_{\rm sys}^2},\qquad \sigma_{\rm sys}=0.10\ {\rm mag}$$

- **Best fit:** the (t₀, μ) with the lowest χ². The reported χ²/dof uses N − 2 degrees of freedom.
- **Fewer than 2 points in the window:** no fit is done. The template is placed 1 day before the anchor and lined up with the single point, and the panel shows a warning.

### Derived quantities

$$D_{\rm eff} = 10^{(\mu+5)/5}\ {\rm pc}$$

This is the distance at which an AT2017gfo-like event would look this bright. Compare it with the host's redshift if one is known; a large mismatch counts against the candidate.

### Parameters (top of the script)

| Constant | Default | Meaning |
|---|---|---|
| `SYS_ERR` | 0.10 mag | Systematic error added in quadrature |
| `FIT_WINDOW` | 10 d | Days after the anchor used in the fit |
| `LATE_CUT` | 15 d | Detections after this count as "outside KN window" |
| `COLORS` | `#56E03A`, `#D42F4B` | ALeRCE g and r colours |

---

## 5. Difference vs apparent magnitude

**Difference magnitude** (`magpsf`) measures only the *change* in brightness. ZTF subtracts a deep reference image from each new image and measures what's left. For a new transient on a galaxy, this is the transient's own light. `isdiffpos = −1` marks sources that got fainter than in the reference. Upper limits come from `diffmaglim`.

**Apparent magnitude** (`mag_corr`) is the *total* brightness: reference flux plus or minus difference flux.

$$m_{\rm app} = -2.5\log_{10}\!\left(10^{-0.4\,m_{\rm ref}} \pm 10^{-0.4\,m_{\rm psf}}\right)$$

ALeRCE only calculates it when there is a point source in the reference image close to the alert position (within about 1.4″, `distnr`). Transients offset from their host often have no apparent light curve.

**For kilonovae, use difference magnitudes.** A kilonova is a new source, so the difference flux *is* the kilonova. Use apparent magnitudes for sources that were already there and vary: variable stars, and AGN when you want the total flux.

---

## 6. How it hooks into ALeRCE

- ALeRCE's light curve is an **ECharts 5.4** chart inside `#lc-main`, loaded by HTMX from the ALeRCE light-curve service. The script finds it with `echarts.getInstanceByDom()`.
- **Reading data:** the script takes the scatter series named `g` and `r` (each point is `[mjd, mag, candid, e_mag, isdiffpos]`), plus `g non-detections` and `r non-detections` (`[mjd, diffmaglim]`).
- **Drawing:** it adds two line series with ids `kn_g` and `kn_r` through `setOption`, which merges them into the existing chart.
- **Re-applying:** ALeRCE redraws the chart from scratch when you change view, which removes the overlay. The script checks every 0.7 s and re-adds it, and re-fits when the data changes.
- **Mode detection:** it reads the `#radio-difference` and `#radio-folded` buttons and the `#lc-check-flux` checkbox.

If ALeRCE renames these elements or series, the script stops finding the plot. Those are the places to update.

### Testing done
- The fit was checked on a synthetic kilonova at μ = 36 with the merger 1.2 days before first detection. It recovered dt = 1.20 d and μ = 35.99 with χ²/dof ≈ 0.02.
- A synthetic slow supernova gave χ²/dof ≈ 149 with 12 detections outside the window.
- Adding, updating and clearing the overlay series was checked against ECharts 5.4.3 in Node.
- **Not tested live on alerce.online.**

---

## 7. Related

- [`python/kn_overlay.py`](python/kn_overlay.py): offline version. It fetches light curves with the `alerce` Python client, runs the same fit, and writes a multi-page PDF and a ranked summary CSV.

  ```bash
  pip install alerce pandas numpy matplotlib
  python python/kn_overlay.py --url "https://alerce.online/?oid=ZTF18aahfkwu&oid=..."
  ```

## References
- Villar, V. A., et al. 2017, *ApJL*, 851, L21: compiled AT2017gfo UV/optical/NIR light curve.
- ALeRCE light-curve service source: `github.com/alercebroker/web-services` (`lightcurve/`).
- ALeRCE ZTF Explorer: `github.com/alercebroker/ztf_explorer`.
