# Semiconductor sandbox

An educational, material-based electronics simulator. Design notes are in `notes/`; the
1D, 2D and 3D prototypes are in `proto1d/`, `proto2d/` and `proto3d/`, and the C++ reference engine is in
`plugins/semisim/`.

## Layout

| Path | What |
|---|---|
| `notes/` | Design documents |
| `proto1d/` | 1D MiniScript prototype (solver, tests, viewer) |
| `proto2d/` | 2D prototype: MOSFET and CMOS inverter cross-sections, tests, viewer (needs the plugin) |
| `proto3d/` | 3D prototype: 3D devices on the native engine, mesher, tests, slice viewer (needs the plugin) |
| `plugins/semisim/` | Our native plugin for raylib-miniscript: the C++ reference engine and its bindings |
| `assets/main.ms` | Default script when the engine runs with no arguments |
| `update-engine.sh` | Copies the engine sources from `../raylib-miniscript` |
| `engine-source.txt` | Which raylib-miniscript commit the copy came from |

`CMakeLists.txt`, `cmake/`, `src/`, `tests/`, `web/`, `raylib/` and the build scripts in
`scripts/` are copies of raylib-miniscript, ignored by git. Don't edit them here: change
them upstream and run `./update-engine.sh` again.

## Building

Needs `../raylib-miniscript` (for the sources) and `../miniscript2` with its generated
C++ sources (see raylib-miniscript's README).

```
./update-engine.sh            # copy engine sources (again, after upstream changes)
scripts/build-desktop.sh      # build into build/mac-arm64 (or your OS and CPU)
build/mac-arm64/raylib-miniscript plugins/semisim/test.ms
```

New plugin folders under `plugins/` are found when CMake configures; run
`scripts/build-desktop.sh` again after adding one.
