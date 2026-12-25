# Container-only setup for the pinned Salmon 1.12.0 BioContainer.
# Pufferfish explicitly asks for en_US.UTF-8 when formatting log counts.
# Its image contains C.utf8, which uses the same decimal point and encoding.
export SALMON_NO_VERSION_CHECK=1
export LC_ALL=C.UTF-8
test -r /usr/lib/locale/C.utf8/LC_NUMERIC || {
    echo 'Salmon container is missing the expected C.utf8 locale' >&2
    exit 1
}
LOCPATH=$(mktemp -d /tmp/salmon-locale.XXXXXXXX)
export LOCPATH
ln -s /usr/lib/locale/C.utf8 "$LOCPATH/en_US.UTF-8"
ln -s /usr/lib/locale/C.utf8 "$LOCPATH/en_US.utf8"
encoding=$(LC_ALL=en_US.UTF-8 /usr/bin/locale charmap 2>&1)
if [ "$encoding" != UTF-8 ]; then
    echo "Salmon container locale check failed: $encoding" >&2
    exit 1
fi
