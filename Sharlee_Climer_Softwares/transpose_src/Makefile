# Makefile for transposing a table
# Sharlee Climer
# July, 2010


CC	= g++
CFLAGS 	= -g
TARGET	= transpose
OBJS	= transpose.o

$(TARGET):	$(OBJS)
		$(CC) -o $(TARGET) $(OBJS)

transpose.o:	transpose.cpp transpose.h timer.h
		$(CC) $(CFLAGS) -c transpose.cpp

clean:
		/bin/rm -f *.o $(TARGET)
