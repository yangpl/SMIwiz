GTK_SYSROOT ?= $(HOME)/.local/gtk3-sysroot
GTK_PC_PATH := $(GTK_SYSROOT)/usr/lib/x86_64-linux-gnu/pkgconfig

# Fall back to the locally extracted GTK3 development packages when the
# system-wide gtk+-3.0 pkg-config file is unavailable.
ifeq ($(shell pkg-config --exists gtk+-3.0 2>/dev/null && echo yes),)
ifneq ($(wildcard $(GTK_PC_PATH)/gtk+-3.0.pc),)
export PKG_CONFIG_SYSROOT_DIR := $(GTK_SYSROOT)
export PKG_CONFIG_PATH := $(GTK_PC_PATH)
endif
endif

all:
	gcc -o gui gui.c `pkg-config --libs --cflags gtk+-3.0` -lm

clean:
	rm -f gui *.o
