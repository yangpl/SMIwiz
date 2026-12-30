# SMIwiz GTK Launcher

This is a GTK3 interface to run `SMIwiz` with editable `inputpar.txt`. It provides a card-based layout with a dark header, grouped parameter controls, a parameter editor, and a live run console.

## Build

Install GTK3 development packages first, for example:

```bash
sudo apt install libgtk-3-dev
```

Then build the launcher:

```bash
cd GUI
make
```

If system-wide GTK3 development files are unavailable, the Makefile can also use a locally extracted sysroot at `~/.local/gtk3-sysroot`.

## Run

```bash
cd GUI
./gui
```

## What It Does

- Select project directory, run directory, and `SMIwiz` binary.
- Configure MPI ranks and select a mode (`0..10`) from the GUI.
- Load and edit `run_dir/inputpar.txt`.
- Edit common parameters in the form (`acquifile`, `vpfile`, `rhofile`, `stffile`, `n1`, `n2`, `n3`, `d1`, `d2`, `d3`, `order`, `nt`, `dt`, `nb`, `eachopt`, `freesurf`, etc.).
- Sync controls:
  - `Text -> Form` parses the editor contents into form fields.
  - `Form -> Text` writes form values back into the editor contents.
- Save `inputpar.txt` (auto-updates `mode=` and applies form values).
- Run `mpirun -n <ranks> <bin> $(cat inputpar.txt)` in the selected run directory.
- View live stdout/stderr logs in the right-side **Run Console** and clear the log with **Clear**.
- Stop a running job with `SIGTERM`.
- Run a post-processing plot command (default `bash plot.sh`) with the **Plot** button.
- Automatically open newly created or updated plot files (`.pdf`, `.png`, `.jpg`, `.jpeg`, `.svg`, `.gif`, `.webp`, `.eps`, `.ps`) after the plot command succeeds. If no file changes are detected, the most recently modified plot file is opened.
- Track status messages with color-coded states in the bottom status bar.
