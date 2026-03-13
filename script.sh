# 1. Delete your old build directory entirely
rm -rf build/

# 2. Copy the new CMakeLists.txt into your project folder
#    (make sure it replaces the old one)

# 3. Verify it has no MPI or add_subdirectory lines
grep -n "MPI\|add_subdirectory" CMakeLists.txt
# Should print nothing

# 4. Fresh configure + build
mkdir build && cd build
cmake ..
make -j$(nproc)