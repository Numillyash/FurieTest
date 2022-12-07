CC=gcc
CFLAGS=-g -Wall -Wextra -O0 
LDFLAGS=-std=c99 -g -Wall -Wextra -O3
SOURCES=new.c bit_LA.c bit_LA.h config.h help.h _file_.c _file_.h _log_.c _log_.h furie_lib/furie.c furie_lib/furie.h
OBJECTS=$(SOURCES:.cpp=.o)
EXECUTABLE=work1

all: $(SOURCES) $(EXECUTABLE)
	
$(EXECUTABLE): $(OBJECTS) 
	$(CC) $(LDFLAGS) $(OBJECTS) -o $@

.cpp.o:
	$(CC) $(CFLAGS) $< -o $@