#!/bin/bash
# usage: build_probe.sh OUTNAME   (links probe + timing seepage + current core lib)
cd /Users/anyuzhe/PycharmProjects/GeoSlopeTunnelStudio/rocksolver/build/native-release
FL="-O3 -DNDEBUG -std=gnu++20 -arch arm64 -isysroot /Applications/Xcode.app/Contents/Developer/Platforms/MacOSX.platform/Developer/SDKs/MacOSX15.5.sdk -I/Users/anyuzhe/PycharmProjects/GeoSlopeTunnelStudio/rocksolver/include"
c++ $FL stage5_terzaghi_refine_control_20260929.cpp seepage_timing_20260930.o librocksolver_core.a -o perf_20260930/$1 && echo LINK_OK
