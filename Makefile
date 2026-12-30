CC = gcc
CFLAGS = -Wall -Wextra -std=c99 -O2 -Iinclude
LDFLAGS = -lm

SRCS = src/poly.c src/solver.c src/rlocus.c src/timedomain.c src/routh.c src/freq.c src/exporter.c src/main.c
OBJS = $(SRCS:.c=.o)

TEST_POLY_SRCS = src/poly.c tests/test_poly.c

ifeq ($(OS),Windows_NT)
	TARGET = rlocus_engine.exe
	TEST_TARGET = test_poly.exe
	PYTHON = python
	RUN_TEST = .\$(TEST_TARGET)
	CLEAN_CMD = cmd /C "del /Q /F src\*.o $(TARGET) $(TEST_TARGET) output.json step_output.json 2>NUL || exit /B 0"
else
	TARGET = rlocus_engine
	TEST_TARGET = test_poly
	PYTHON = python3
	RUN_TEST = ./$(TEST_TARGET)
	CLEAN_CMD = rm -f $(OBJS) $(TARGET) $(TEST_TARGET) output.json step_output.json
endif

.PHONY: all run test clean

all: $(TARGET)

$(TARGET): $(OBJS)
	$(CC) $(CFLAGS) $(OBJS) -o $(TARGET) $(LDFLAGS)

src/%.o: src/%.c
	$(CC) $(CFLAGS) -c $< -o $@

test: $(TEST_POLY_SRCS)
	$(CC) $(CFLAGS) $(TEST_POLY_SRCS) -o $(TEST_TARGET) $(LDFLAGS)
	$(RUN_TEST)

run: $(TARGET)
	$(PYTHON) ui/app_gui.py

clean:
	$(CLEAN_CMD)