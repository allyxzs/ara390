#!/bin/sh
# Bootstrap abreviado do Liberty Eiffel (release Bell) para o ARA 390.
#
# O install.sh oficial compila o germ em C sequencialmente, recompila
# o compilador duas vezes (T1/T2) e constrói ~15 ferramentas; aqui
# compilamos o germ em paralelo (a seção é marcada "parallelizable"
# no próprio compile_to_c.make) e só as três ferramentas de que o
# ARA 390 precisa: compile_to_c, compile e se. O resultado fica em
# ${1:-~/eiffel-ara390}/bell/target/bin/se, com a configuração em
# ~/.config/liberty-eiffel (symlink, como faz o install.sh).
set -eu
DEST=${1:-"$HOME/eiffel-ara390"}
BELL="$DEST/bell"
TARGET="$BELL/target"
JOBS=$(nproc 2>/dev/null || echo 4)

if [ ! -d "$BELL" ]; then
    mkdir -p "$DEST"
    curl -sL -o "$DEST/bell.tar.gz" \
        https://download.savannah.gnu.org/releases/liberty-eiffel/bell.tar.gz
    tar xzf "$DEST/bell.tar.gz" -C "$DEST" --no-same-owner
fi

mkdir -p "$TARGET/bin/compile_to_c.d" "$TARGET/bin/compile.d" \
    "$TARGET/bin/se.d" "$TARGET/liberty-eiffel"

cat > "$TARGET/liberty-eiffel/liberty.se" <<EOF
[General]
bin: $TARGET/bin
sys: $BELL/sys
short: $BELL/resources/short
os: UNIX
flavor: Linux
tag: 3
jobs: $JOBS

[Environment]
path_liberty: $BELL/
path_liberty_core: $BELL/src/lib/
path_liberty_extra: $BELL/src/wrappers/
path_liberty_staging: $BELL/src/staging/
path_smarteiffel: $BELL/src/smarteiffel/
path_tools: $BELL/src/tools/
path_tutorial: $BELL/tutorial/
hyphen: -

[Loadpath]
liberty_core: \${path_liberty_core}loadpath.se
liberty_extra: \${path_liberty_extra}loadpath.se
liberty_staging: \${path_liberty_staging}loadpath.se
test: \${path_liberty}test/loadpath.se
smarteiffel: \${path_smarteiffel}loadpath.se
tools: \${path_tools}loadpath.se
tutorial: \${path_tutorial}loadpath.se

[Tools]
ace_check: ace_check
c2c: compile_to_c
c: compile
class_check: class_check
clean: clean
doc: eiffeldoc
find: finder
make: se_make.sh
mock: mock
pretty: pretty
short: short
test: eiffeltest
test_ng: eiffeltest_ng
test_server: eiffeltest_server
wrap: wrappers_generator
x_int: extract_internals

[boost]
c_compiler_type: gcc
c_compiler_path: gcc
c_compiler_options: -pipe -O1
c_linker_path: gcc
c_linker_options: -Xlinker -no-as-needed
cpp_compiler_type: g++
cpp_compiler_path: g++
cpp_compiler_options: -pipe -O1
cpp_linker_path: gcc
cpp_linker_options: -Xlinker -no-as-needed

[no_check]
c_compiler_type: gcc
c_compiler_path: gcc
c_compiler_options: -pipe -O1
c_linker_path: gcc
c_linker_options: -Xlinker -no-as-needed
cpp_compiler_type: g++
cpp_compiler_path: g++
cpp_compiler_options: -pipe -O1
cpp_linker_path: gcc
cpp_linker_options: -Xlinker -no-as-needed

[all_check]
c_compiler_type: gcc
c_compiler_path: gcc
c_compiler_options: -pipe -O1
c_linker_path: gcc
c_linker_options: -Xlinker -no-as-needed
cpp_compiler_type: g++
cpp_compiler_path: g++
cpp_compiler_options: -pipe
cpp_linker_path: gcc
cpp_linker_options: -Xlinker -no-as-needed
EOF

mkdir -p "$HOME/.config"
ln -sfn "$TARGET/liberty-eiffel" "$HOME/.config/liberty-eiffel"

# 1) germ em C do compile_to_c, em paralelo
cd "$BELL/resources/smarteiffel-germ"
grep '^gcc -pipe' compile_to_c.make | sed 's/-O2/-O1/' > /tmp/ara390-germ-cmds.txt
xargs -a /tmp/ara390-germ-cmds.txt -P "$JOBS" -I{} sh -c '{}'
grep -v '^#' compile_to_c.make | tail -2 | head -1 | sh
cp a.out "$TARGET/bin/compile_to_c.d/compile_to_c"
cp compile_to_c.id compile_to_c.h "$TARGET/bin/compile_to_c.d/" 2>/dev/null || true
ln -sf compile_to_c.d/compile_to_c "$TARGET/bin/compile_to_c"

# 2) ferramenta compile
cd "$TARGET/bin/compile.d"
../compile_to_c -boost -no_gc -no_split compile -o compile
gcc -pipe -O1 -c -x c compile.c
gcc -Xlinker -no-as-needed -o compile compile.o -x none
ln -sf compile.d/compile "$TARGET/bin/compile"

# 3) ferramenta se (interface de todas as outras)
cd "$TARGET/bin/se.d"
../compile -boost -no_gc -no_split se -o se
ln -sf se.d/se "$TARGET/bin/se"

"$TARGET/bin/se" -version | head -3
echo "Liberty Eiffel pronto em $TARGET/bin/se"
