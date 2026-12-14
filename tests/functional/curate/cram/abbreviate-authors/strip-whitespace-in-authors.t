Setup

  $ export AUGUR="${AUGUR:-$TESTDIR/../../../../../bin/augur}"

Whitespace in author list gets stripped out

  $ echo '{"authors":"Troesemeier,J.-H.,    Musso,D., Bluemel,J. and     Baylis,S.A."}' \
  >   | ${AUGUR} curate abbreviate-authors
  {"authors": "Troesemeier et al."}

Whitespace is trimmed from around names, and a whitespace-only field uses the default.

  $ cat <<'~~' | ${AUGUR} curate abbreviate-authors --default-value unknown
  > {"authors":"  Jane  Doe ; Lee "}
  > {"authors":" Jane Doe  "}
  > {"authors":" Jane Doe et al. "}
  > {"authors":" \t "}
  > ~~
  {"authors": "Jane Doe et al."}
  {"authors": "Jane Doe et al."}
  {"authors": "Jane Doe et al."}
  {"authors": "unknown"}
