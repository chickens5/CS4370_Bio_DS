# Makefile for normalizing a list of values while retaining order and IDs
# Sharlee Climer
# August 2024


CC	= g++
CFLAGS 	= -g
TARGET	= normalize
OBJS	= normalize.o

$(TARGET):	$(OBJS)
		$(CC) -o $(TARGET) $(OBJS)

normalize.o:	normalize.cpp normalize.h timer.h
		$(CC) $(CFLAGS) -c normalize.cpp

clean:
		/bin/rm -f *.o $(TARGET)
