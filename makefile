.DEFAULT_GOAL := all
.PHONY: all check install clean run libs
all check install clean libs:
	+$(MAKE) -C src $@

run:
	+$(MAKE) -C src run $(if $(CONFIG),CONFIG="$(abspath $(CONFIG))")
