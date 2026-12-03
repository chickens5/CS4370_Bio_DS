# Makefile for Difference in 2-cluster Distances (d2d)
# Sharlee Climer
# June, 2023


CC	= g++
CFLAGS 	= -O3 -march=native -flto
TARGET	= d2d
OBJS	= d2d.o normalize.o

$(TARGET):	$(OBJS)
		$(CC) -o $(TARGET) $(OBJS)
   
normalize.o:  normalize.cpp normalize.h
		$(CC) $(CFLAGS) -c normalize.cpp

d2d.o:	d2d.cpp d2d.h timer.h
		$(CC) $(CFLAGS) -c d2d.cpp

clean:
		/bin/rm -f *.o $(TARGET)
