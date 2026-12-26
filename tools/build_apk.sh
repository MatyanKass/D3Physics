#!/bin/bash
# Builds the native demo into build/D3Physics-demo.apk with the Android SDK alone: no Gradle, nothing downloaded.
# Needs: ANDROID_HOME (a platform, build-tools and an NDK), a JDK 11 or newer, cmake, ninja.
#   ABIS="arm64-v8a" tools/build_apk.sh     only one kind of processor
#   KEYSTORE=/path tools/build_apk.sh       the same key as last time (password android), so that it installs over it
# The key is a throwaway debug key, made here when there is none and never part of the repository.
set -e
cd "$(dirname "$0")/.."
SDK=${ANDROID_HOME:?set ANDROID_HOME to the Android SDK}
NDK=${NDK:-$(ls -d "$SDK"/ndk/27.* 2>/dev/null | sort -V | tail -1)}
[ -n "$NDK" ] || NDK=$(ls -d "$SDK"/ndk/* | sort -V | tail -1)
BT=$(ls -d "$SDK"/build-tools/3[5-9]* | sort -V | tail -1)
JAR=$(ls -d "$SDK"/platforms/android-3[5-9]*/android.jar | sort -V | head -1)
ABIS=${ABIS:-arm64-v8a armeabi-v7a}
SRC=examples/native/android
OUT=build/apk; mkdir -p $OUT; rm -rf $OUT/tree $OUT/java $OUT/res.zip $OUT/*.apk; mkdir -p $OUT/tree $OUT/java
# the models are made once, by a program for this machine
cmake -S examples/native/models -B $OUT/models -G Ninja -DCMAKE_BUILD_TYPE=Release > $OUT/models.cmake.log
cmake --build $OUT/models --target models_bake -j "${J:-2}"
$OUT/models/models_bake $OUT/models/models.bin $OUT/models/models.new.h
cmp -s $OUT/models/models.new.h $OUT/models/models.gen.h || cp $OUT/models/models.new.h $OUT/models/models.gen.h
for abi in $ABIS; do
  cmake -S examples/native -B $OUT/$abi -G Ninja -DCMAKE_BUILD_TYPE=Release -DCMAKE_TOOLCHAIN_FILE="$NDK/build/cmake/android.toolchain.cmake" \
    -DANDROID_ABI=$abi -DANDROID_PLATFORM=android-21 -DANDROID_STL=c++_static -DD3_MODELS_H="$PWD/$OUT/models/models.gen.h" > $OUT/$abi.cmake.log
  cmake --build $OUT/$abi --target d3physicsdemo -j "${J:-2}"
  mkdir -p $OUT/tree/lib/$abi
  "$NDK"/toolchains/llvm/prebuilt/*/bin/llvm-strip --strip-unneeded -o $OUT/tree/lib/$abi/libd3physicsdemo.so $OUT/$abi/libd3physicsdemo.so
done
javac -nowarn -Xlint:-options -source 11 -target 11 -classpath "$JAR" -d $OUT/java $(find $SRC/java -name '*.java')
"$BT/d8" --release --min-api 21 --lib "$JAR" --output $OUT/tree $(find $OUT/java -name '*.class')
"$BT/aapt2" compile --dir $SRC/res -o $OUT/res.zip
"$BT/aapt2" link -I "$JAR" --manifest $SRC/AndroidManifest.xml --min-sdk-version 21 --target-sdk-version 35 \
  --version-code "${VERSION_CODE:-1}" --version-name "0.1.${VERSION_CODE:-1}" -o $OUT/base.apk $OUT/res.zip
python3 - $OUT <<'PY'
import sys, zipfile, os
out = sys.argv[1]
with zipfile.ZipFile(out + '/base.apk', 'a') as z:
    for d, _, fs in sorted(os.walk(out + '/tree')):
        for f in sorted(fs):   # libraries stay unpacked: Android maps them straight from the file
            p = os.path.join(d, f)
            z.write(p, os.path.relpath(p, out + '/tree'), zipfile.ZIP_STORED if f.endswith('.so') else zipfile.ZIP_DEFLATED)
PY
"$BT/zipalign" -f -P 16 4 $OUT/base.apk $OUT/aligned.apk
KEY=${KEYSTORE:-$OUT/debug.keystore}
[ -f "$KEY" ] || keytool -genkeypair -keystore "$KEY" -storetype PKCS12 -storepass android -keypass android -alias androiddebugkey \
  -keyalg RSA -keysize 2048 -validity 10000 -dname "CN=Android Debug,O=Android,C=US" 2>/dev/null
"$BT/apksigner" sign --ks "$KEY" --ks-pass pass:android --ks-key-alias androiddebugkey --out build/D3Physics-demo.apk $OUT/aligned.apk
"$BT/apksigner" verify --min-sdk-version 21 build/D3Physics-demo.apk
ls -l build/D3Physics-demo.apk
