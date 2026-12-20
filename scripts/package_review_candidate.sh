#!/usr/bin/env bash
# Build and test one platform from the exact checked-out commit; never publish.
set -euo pipefail
trap 'echo "STOP: distribution build failed at line $LINENO" >&2' ERR
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
cd "$ROOT"
OUT="${1:?provide an external output directory}"
mkdir -p "$OUT"
OUT="$(cd "$OUT" && pwd)"
case "$OUT/" in "$ROOT/"*) echo 'STOP: output must be outside the checkout' >&2; exit 2;; esac
for c in git java javac mvn native-image python3 samtools shasum; do
    command -v "$c" >/dev/null || { echo "STOP: missing $c" >&2; exit 2; }
done
VERSION="$(python3 -c 'import xml.etree.ElementTree as E; print(E.parse("pom.xml").getroot().find("{http://maven.apache.org/POM/4.0.0}version").text)')"
SHA="$(git rev-parse HEAD)"
SHORT="$(git rev-parse --short=12 HEAD)"
[[ -z "$(git status --porcelain)" ]] || { git status --short >&2; exit 2; }
case "$(uname -s)" in Darwin) OS=macos;; Linux) OS=linux;; *) exit 2;; esac
case "$(uname -m)" in arm64|aarch64) ARCH=arm64;; x86_64) ARCH=x64;; *) exit 2;; esac
export APAURA_SC_BACKEND=source
unset APAURA_NATIVE_EXECUTABLE
mkdir -p "$OUT/logs" "$OUT/assets" "$OUT/nojava" "$OUT/native_package"
{
    git log -1 --format=fuller
    uname -a
    java -version
    mvn -version
    native-image --version
    samtools --version
} > "$OUT/logs/environment.txt" 2>&1
# Official full Maven build through build.sh, followed by both integration suites.
bash tests/run_tests.sh 2>&1 | tee "$OUT/logs/jvm_integration.log"
grep -Eq 'Tests run: [0-9]+, Failures: 0, Errors: 0, Skipped: 0' "$OUT/logs/jvm_integration.log"
grep -Fq "All APAURA v${VERSION} synthetic tests passed." "$OUT/logs/jvm_integration.log"
bash tests/run_statistical_closure.sh "$OUT/jvm_statistical" 2>&1 | tee "$OUT/logs/jvm_statistical.log"
cp -R target/surefire-reports "$OUT/jvm_surefire"
JAR="APAURA-v${VERSION}-review.${SHORT}.jar"
cp target/APAURA.jar "$OUT/assets/$JAR"
# Full Maven native build, not -DskipTests.
mvn -B clean verify -Pnative 2>&1 | tee "$OUT/logs/native_build.log"
test -x target/apaura
cp -R target/surefire-reports "$OUT/native_surefire"
cat > "$OUT/nojava/java" <<'NOJAVA'
#!/usr/bin/env bash
echo 'UNEXPECTED JAVA CHILD' >&2
exit 97
NOJAVA
chmod +x "$OUT/nojava/java"
PATH="$OUT/nojava:$PATH" APAURA_NATIVE_EXECUTABLE="$ROOT/target/apaura" bash tests/run_tests.sh 2>&1 | tee "$OUT/logs/native_integration.log"
PATH="$OUT/nojava:$PATH" APAURA_NATIVE_EXECUTABLE="$ROOT/target/apaura" bash tests/run_statistical_closure.sh "$OUT/native_statistical" 2>&1 | tee "$OUT/logs/native_statistical.log"
if grep -Fq 'UNEXPECTED JAVA CHILD' "$OUT/logs/native_integration.log" "$OUT/logs/native_statistical.log"; then exit 1; fi
for mode in run-direct run-isoquant run-3seq architecture sc_replicated; do
    for table in apa.tsv apa_events.tsv apa_sites.tsv; do
        cmp "$OUT/jvm_statistical/$mode/$table" "$OUT/native_statistical/$mode/$table"
    done
    if [[ "$mode" != sc_replicated ]]; then
        cmp "$OUT/jvm_statistical/$mode/details/exchangeable_dm_statistics.tsv" "$OUT/native_statistical/$mode/details/exchangeable_dm_statistics.tsv"
    fi
done
file target/apaura | tee "$OUT/logs/native_file.txt"
case "$OS-$ARCH" in
    macos-arm64) grep -Eq 'Mach-O.*arm64' "$OUT/logs/native_file.txt";;
    macos-x64) grep -Eq 'Mach-O.*x86_64' "$OUT/logs/native_file.txt";;
    linux-arm64) grep -Ei 'ELF.*(aarch64|ARM aarch64)' "$OUT/logs/native_file.txt";;
    linux-x64) grep -Ei 'ELF.*(x86-64|x86_64)' "$OUT/logs/native_file.txt";;
esac
./target/apaura version > "$OUT/logs/native_version.txt" 2>&1
cp target/apaura "$OUT/native_package/apaura"
cp LICENSE docs/REVIEW_CANDIDATE_DISTRIBUTION.md "$OUT/native_package/"
cat > "$OUT/native_package/BUILD_INFO.txt" <<EOF
APAURA internal version: $VERSION
Source commit: $SHA
Platform: $OS-$ARCH
Status: review candidate; scientific gates open; recovered-source licensing resolved
Full Maven, JVM and native synthetic suites: PASS
Selected JVM/native table parity: PASS
Native plot-region execution and scientific validation: NOT ESTABLISHED
EOF
cp "$OUT/native_package/BUILD_INFO.txt" "$OUT/assets/BUILD_INFO_${OS}-${ARCH}.txt"
ASSET="apaura-v${VERSION}-review.${SHORT}-${OS}-${ARCH}.tar.gz"
tar -czf "$OUT/assets/$ASSET" -C "$OUT/native_package" apaura LICENSE REVIEW_CANDIDATE_DISTRIBUTION.md BUILD_INFO.txt
(
    cd "$OUT/assets"
    shasum -a 256 "$JAR" > "$JAR.sha256"
    shasum -a 256 "$ASSET" > "$ASSET.sha256"
    shasum -a 256 -c "$JAR.sha256"
    shasum -a 256 -c "$ASSET.sha256"
)
# Avoid committing regenerated fixtures or packages.
git status --short > "$OUT/logs/post_build_git_status.txt"
git diff --exit-code HEAD -- src pom.xml build.sh scripts .github docs README.md CHANGELOG.md CITATION.cff
printf '%s\n' "SOURCE_COMMIT: $SHA" "PLATFORM: $OS-$ARCH" 'MAVEN_JVM_NATIVE_SYNTHETIC: PASS' 'SELECTED_OUTPUT_PARITY: PASS' 'SC_NATIVE_SOURCE_DISPATCH: PASS_SYNTHETIC' 'STATISTICAL_AND_BIOLOGICAL_VALIDATION: OPEN' 'LICENSING: GPL-3.0-only; see NOTICE.md' 'PUBLIC_RELEASE: NOT PERFORMED' > "$OUT/STATUS.txt"
cat "$OUT/STATUS.txt"
ls -lh "$OUT/assets"
