Setup

  $ export AUGUR="${AUGUR:-$TESTDIR/../../../../../bin/augur}"

Test a rule with different casing for the annotations.

  $ cat >rules.tsv <<~~
  > North America/USA/CA/*	North America/USA/California/*
  > ~~

Rule matching is case-insensitive and the output matches the casing of the annotations.

  $ echo '{"region": "North America", "country": "USA", "division": "CA", "location": "Los Angeles"}' \
  >   |  ${AUGUR} curate apply-geolocation-rules \
  >       --geolocation-rules rules.tsv
  {"region": "North America", "country": "USA", "division": "California", "location": "Los Angeles"}

Rule matching is case-insensitive by default, so raw values with mismatched casing will still get updated.

  $ echo '{"region": "North America", "country": "USA", "division": "Ca", "location": "Los Angeles"}' \
  >   |  ${AUGUR} curate apply-geolocation-rules \
  >       --geolocation-rules rules.tsv
  {"region": "North America", "country": "USA", "division": "California", "location": "Los Angeles"}

With default rules disabled, only the custom rule can change the division.

  $ echo '{"region": "North America", "country": "USA", "division": "Ca", "location": "Los Angeles"}' \
  >   |  ${AUGUR} curate apply-geolocation-rules \
  >       --geolocation-rules rules.tsv \
  >       --no-default-rules --case-sensitive
  {"region": "North America", "country": "USA", "division": "Ca", "location": "Los Angeles"}

An exact mixed-case match still applies when case-sensitive matching is enabled.

  $ echo '{"region": "North America", "country": "USA", "division": "CA", "location": "Los Angeles"}' \
  >   | ${AUGUR} curate apply-geolocation-rules \
  >       --no-default-rules --geolocation-rules rules.tsv --case-sensitive
  {"region": "North America", "country": "USA", "division": "California", "location": "Los Angeles"}

A lowercase rule must not match a mixed-case input in case-sensitive mode.

  $ cat >rules.tsv <<~~
  > north america/usa/ca/*	*/*/California/*
  > ~~
  $ echo '{"region": "North America", "country": "USA", "division": "CA", "location": "Los Angeles"}' \
  >   | ${AUGUR} curate apply-geolocation-rules \
  >       --no-default-rules --geolocation-rules rules.tsv --case-sensitive
  {"region": "North America", "country": "USA", "division": "CA", "location": "Los Angeles"}
