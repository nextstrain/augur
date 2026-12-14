Setup

  $ source "$TESTDIR"/_setup.sh

Calling `augur validate` without a subcommand should print the same help output
as `augur validate --help` on stdout, emit nothing on stderr, and exit with code 2.

  $ ${AUGUR} validate > no-subcommand.out 2> no-subcommand.err
  [2]

  $ test ! -s no-subcommand.err

  $ ${AUGUR} validate --help > help.out

  $ diff -u help.out no-subcommand.out
