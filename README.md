# MSCD_AUTOMATOR

Two surface analysis tools in one Flask site.

- **MSCD Solver** builds `cluster.i` from `input_cluster.txt`, generates the phase shifts and radial matrices (ps/rm) and runs the full XPD simulation (MSCD with MPI). It plots the theoretical and the experimental patterns.
- **IV Curve** reads LEED IV curves from a folder of images.

There are three ways to run it. The first needs Docker and internet only to build. The other two run offline in the terminal.

## 1. Website (Docker)

```
./run build   # builds the mscd-solver image
./run dev     # http://localhost:5000, reloads when a .py changes
./run prod    # gunicorn, restart unless-stopped
./run down
./run logs
```

## 2. Terminal on Linux, without Docker

Install the compilers, MPI, the 32 bit C library (`psrm.x` and `phsh1` are 32 bit binaries) and the Python libraries once, with internet.

```
bash install_dependencies.sh   # Debian / Ubuntu
bash install_fedora.sh         # Fedora / RHEL
bash install_suse.sh           # openSUSE
```

After that it runs offline. Put your input in the project folder as `input_cluster.txt` and the experimental file named in its first line inside `arquivos/`. The example is in `arquivos/inputexample.txt` with `arquivos/experimentalexample.txt`.

```
cp arquivos/inputexample.txt input_cluster.txt
./run_all.sh     # full simulation, the result is arquivos/teory.out
./run_half.sh    # only ps & rm (arquivos/ps*.1.txt and arquivos/rm*.txt)
./Rteorico.sh    # polar plot and R-factor in grafico_polar3.png
```

## 3. USB stick, offline with Docker

On a machine with internet, inside the project folder

```
./run pacote
```

writes `mscd_project.tar` (the image). Copy `install_and_run_usb.sh`, `docker-29.0.1.tgz` and `mscd_project.tar` to the stick. On the offline machine run `./install_and_run_usb.sh` from the stick. It installs Docker from the `.tgz` if needed, loads the image and creates `input_and_output_files/` with the example input. Put your `input_cluster.txt` and experimental file there and run the script again. The results (`teory.out`, `grafico_polar3.png`, `mscdout.txt`) come back to the same folder.

## Input notes

- The input file must be named `input_cluster.txt`. It is the reference for `cluster.i`.
- The experimental file must be in the MSCD format.
- The phase shift program accepts only one basis vector in `input_cluster.txt`. You can still use this tool only to create the ps and rm files and run your own simulations with them.
- Each element needs an `atelem.<symbol>` file in `arquivos/`. For a new element, `arquivos/gerador_atelem_dinamico.py` writes `Atorb.<symbol>` and runs `phsh0` to build it (set the range of atomic numbers at the end of the script).
