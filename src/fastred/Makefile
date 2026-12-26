CFLAGS ?= -O3 -std=c11 -Wall -Wextra
ifeq ($(shell uname -s),Darwin)
LIB = libfastred.dylib
SHARED = -dynamiclib
else
LIB = libfastred.so
SHARED = -shared -fPIC
CPPFLAGS += -D_POSIX_C_SOURCE=200809L
endif

all: $(LIB) naive

# Erst in eine temporäre Datei schreiben: parallele Prozesse sehen so nie eine
# halb geschriebene Bibliothek.
$(LIB): fastred.c Makefile
	$(CC) $(CPPFLAGS) $(CFLAGS) $(SHARED) -o $@.tmp$$$$ $< && mv -f $@.tmp$$$$ $@

naive: naive.c Makefile
	$(CC) $(CPPFLAGS) $(CFLAGS) -o $@ $<

clean:
	rm -f libfastred.dylib libfastred.so naive

.PHONY: all clean
