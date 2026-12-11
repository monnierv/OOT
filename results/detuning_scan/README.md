# Combined OOT detuning viewer

Start the window with `julia --threads=12 OOTVisualizer.jl`. To prepare the cache without opening a window, run `julia --threads=12 OOTVisualizer.jl --precompute`. The API entry point is `OOTVisualizer.visualize_detuning_scan()`.

The slider links **bare** 556 nm detuning and angled-pair power. It opens at −500 kHz with 0% angled power and reaches 11.54 mW total at −1050 kHz (100% on the browser readout, equivalent to 22.4% of the original 51.5 mW). The displaced beams remain on at 206 mW. The three angled pairs use their original relative phases, up to 11.54 mW total power. The browser waist selector switches between 100, 120, and 200 µm without rescaling power. The 120 µm preset follows the same scalar-corrected center detuning ramp as the 100 µm preset, using adjusted bare-detuning bounds. The center readout subtracts the differential scalar Stark shift from the bare detuning. The dressed transitions have additional vector and tensor shifts. The three displaced pairs have reversed helicities, 206 mW total power, 500 µm waists, and 200 µm separation. Cooling helicities are (+, −, −) for the positive Cartesian cooling directions. The calculation uses zero atom velocity, technical noise, and background field. It uses the grating-frame slice (u=x_g), (v=(y_g+z_g)/\sqrt 2) over ±500 µm on both axes.

Precomputation reuses the optical Hamiltonians and bare cooling dipoles at each position. At each detuning sample it scales the angled Stark Hamiltonian by the power fraction, adds the displaced Stark Hamiltonian, and diagonalizes the result. It resolves absorption and stimulated emission at each sampled detuning. During playback the slider interpolates both projected force components. The logarithmic color range is fixed from the full precomputed series. Arrows show direction at constant length and are omitted below the color-scale floor. Zoom increases the arrow sampling density from 14 to 22 positions per axis using bilinear interpolation of the projected force components. The browser Play button runs an eight-second cosine cycle with zero sweep speed at each endpoint. Pause holds the current detuning. The browser zoom slider changes the visible region from ±500 µm to ±50 µm around the origin. After zooming, use the arrow buttons or arrow keys to pan within the map. Frame restores the full centered view. For display only, colors below (10^{-4}) of the peak force magnitude are clipped to the lower limit.

Caches are written atomically. The key includes the Julia version, grid, detuning increment, and hashes of the contributing source files. Interpolation checks compare interval midpoints directly with the existing stationary scattering solver at representative positions and the most curved sampled interval in each detuning band.

Two 81 × 81 spatial grids cover ±500 µm and ±125 µm, with spacings of 12.5 µm and 3.125 µm respectively. Each grid has 233 detuning samples at approximately 2.37 kHz spacing. The browser uses the fine grid when the entire visible region falls inside it. See [validation.txt](validation.txt) for the direct midpoint comparisons.

## Browser viewer

From the OOT repository root, export the existing cache if needed and serve the viewer locally.

```sh
julia --threads=12 results/detuning_scan/export_browser.jl --cache-only
python3 -m http.server 8765 --bind 127.0.0.1 --directory results/detuning_scan
```

Open [the detuning viewer](http://127.0.0.1:8765/detuning_scan.html) in a browser. If the HTML and the binaries already exist, start with the server command. The page streams `forces.f32` and `forces_center.f32`, loads the two binaries for each alternate waist when selected, shows download progress, and enables the slider after drawing the first map. The binary stores little-endian Float32 force components in units of 10⁻²⁴ N, ordered by component, u, v, then detuning, with component varying fastest.

The exporter displays progress in the terminal. The `--cache-only` flag requires a matching Julia cache. Omit it to allow generation of missing maps.
