# Beagle 5.5 (27Feb25.75f) with the bref3 converter from the same release. The biocontainer, pinned by digest,
# ships beagle.jar only; bref3.jar comes from the Beagle website and is checked against the SHA-256 recorded here.
FROM quay.io/biocontainers/beagle:5.5_27Feb25.75f--hdfd78af_1@sha256:a7e7e7b7904c0db6e0b3bf8e3ccf474975be858f3ea29f33f7f2ff2e52931cde
ADD --chmod=644 --checksum=sha256:6166426f63b2c1cfed9e2cda2f9ba59ef3b3c19fdfc988a9ec6036358457e3f2 \
    https://faculty.washington.edu/browning/beagle/bref3.27Feb25.75f.jar /usr/local/share/bref3.jar
