# Group Review

Group Review organizes calculations and results by their roles, divergence cancellations and Feynman diagram topologies, with linked source text and diagrams.

From the Tau2EMatch root, run `python group_review/generate_review.py`, then `python group_review/launcher.py` (use `python3` where needed). Index generation requires `mpmath`, already listed in the project Python dependencies.

After generation, `group_review/index.html` also supports offline browsing. The launcher enables local Save/Save as and opening files with the file manager or default application; it provides no calculation-execution interface. Save as requires Tk.

Review records are saved in local `indexdat.dat`. Personal records, generated indexes and caches are excluded from Git. The bundled `feynman-data.js` supplies 405 SVG drawings. Calculation outputs appear when generated locally; missing outputs are shown as unavailable.
