# A small front door to the existing CMake build; no separate compiler rules.
.DEFAULT_GOAL := all
.NOTPARALLEL:
.PHONY: all fast test example perl-example clean help

all: fast

fast:
	@sh fast/build.sh build

test:
	@sh fast/build.sh test

example:
	@sh fast/build.sh example

perl-example:
	@sh fast/build.sh perl-example

clean:
	@sh fast/build.sh clean

help:
	@sh fast/build.sh help
