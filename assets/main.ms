// Default script for the semiconductor sandbox engine build.
print "Semiconductor sandbox engine (raylib-miniscript + semisim plugin)."
print "Run a script, e.g.:  build/mac-arm64/raylib-miniscript proto1d/view.ms"
if plugins.hasIndex("semisim") then print "semisim plugin " + plugins.semisim.version + " loaded: " + plugins.semisim.loaded
