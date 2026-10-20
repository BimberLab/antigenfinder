#!/bin/bash
# Installs netMHCpan into /opt/netMHCpan if a licensed tarball is present in /vendor.
#
# Expected files:
#   netMHCpan-4.1b.Linux.tar.gz  or  netMHCpan-4.2*.Linux.tar.gz
set -euo pipefail

SRC_DIR=${1:-/vendor}
DEST=/opt/netMHCpan

shopt -s nullglob
tarballs=(${SRC_DIR}/netMHCpan-*.tar.gz)

for t in "${tarballs[@]}"; do
    case "$(basename "$t")" in
        *Darwin*|*darwin*)
            echo "${t} is a macOS build; the image needs the Linux tarball. For a local macOS install, set ANTIGENFINDER_NETMHCPAN instead." >&2
            exit 1
            ;;
    esac
done
if [ ${#tarballs[@]} -eq 0 ]; then
    echo "No netMHCpan tarball in ${SRC_DIR}; building without netMHCpan"
    exit 0
fi
if [ ${#tarballs[@]} -gt 1 ]; then
    echo "More than one netMHCpan tarball in ${SRC_DIR}: ${tarballs[*]}" >&2
    exit 1
fi

tmp=$(mktemp -d)
tar -xzf "${tarballs[0]}" -C "${tmp}"
extracted=$(find "${tmp}" -mindepth 1 -maxdepth 1 -type d | head -1)
rm -rf "${DEST}"
mv "${extracted}" "${DEST}"
rm -rf "${tmp}"

if [ ! -d "${DEST}/data" ]; then
    if [ -f "${SRC_DIR}/data.tar.gz" ]; then
        tar -xzf "${SRC_DIR}/data.tar.gz" -C "${DEST}"
    else
        version=$(basename "${tarballs[0]}" | sed -E 's/^netMHCpan-([0-9]+\.[0-9]+).*/\1/')
        curl -fsSL "https://services.healthtech.dtu.dk/services/NetMHCpan-${version}/data.tar.gz" | tar -xz -C "${DEST}"
    fi
fi

# The launcher is a tcsh script with a hard-coded install location:
sed -i -E "s#^setenv[[:space:]]+NMHOME.*#setenv NMHOME ${DEST}#" "${DEST}/netMHCpan"
if ! grep -q "^setenv NMHOME ${DEST}\$" "${DEST}/netMHCpan"; then
    echo "Could not set NMHOME in ${DEST}/netMHCpan" >&2
    exit 1
fi

chmod -R a+rX "${DEST}"
ln -sf "${DEST}/netMHCpan" /usr/local/bin/netMHCpan

# Test the launcher
smoke=$(mktemp -d /tmp/nmpXXXX)
printf 'NLVPMVATV\n' > "${smoke}/p.txt"
(cd "${smoke}" && TMPDIR="${smoke}" netMHCpan -p -f p.txt -a HLA-A02:01 -BA -xls -xlsfile o.xls > run.log 2>&1)
if ! grep -q NLVPMVATV "${smoke}/o.xls" 2>/dev/null; then
    echo "netMHCpan smoke test failed; see below" >&2
    tail -20 "${smoke}/run.log" >&2
    exit 1
fi
rm -rf "${smoke}"
echo "Installed $(basename "${tarballs[0]}") to ${DEST}"
