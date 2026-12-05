# Makefile for extracting rows
# Sharlee Climer
# July, 2010


CC	= g++
CFLAGS 	= -g
TARGET	= extractRows
OBJS	= extractRows.o

$(TARGET):	$(OBJS)
		$(CC) -o $(TARGET) $(OBJS)

extractRows.o:	extractRows.cpp extractRows.h timer.h
		$(CC) $(CFLAGS) -c extractRows.cpp

clean:
		/bin/rm -f *.o $(TARGET)
