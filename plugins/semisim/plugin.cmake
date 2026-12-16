# semisim: Apple's Accelerate framework supplies the sparse LU of sparse.h
# (used at run time on macOS 15.5 and later; other platforms use GMRES + ILU).
if(APPLE)
    target_link_libraries(raylib-miniscript "-framework Accelerate")
endif()
