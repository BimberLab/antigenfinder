## netMHCpan

netMHCpan is free for academic use, but each user must accept the DTU license and it cannot be redistributed. It is therefore never included in the public `ghcr.io/bimberlab/antigenfinder` image.

Request the **Linux** build. A macOS build cannot go in the image, which is linux/amd64; for a local macOS install, skip this folder and use the environment variable below.

1. Request the Linux build from https://services.healthtech.dtu.dk/services/NetMHCpan-4.1/
2. Save the tarball here unchanged, e.g. `vendor/netMHCpan-4.1b.Linux.tar.gz`. For 4.1 you may also add DTU's `data.tar.gz`; otherwise the build downloads it.
3. Build locally: `docker build --platform linux/amd64 -t antigenfinder:full .`

Without Docker, or on a cluster with an existing install, skip all this and point antigenfinder at your binary:
`export ANTIGENFINDER_NETMHCPAN=/path/to/netMHCpan-4.2/netMHCpan`