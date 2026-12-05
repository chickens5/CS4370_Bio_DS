# Makefile for correlation measure for gene expression data
# Sharlee Climer


CC	= g++
CFLAGS 	= -O3 -march=native -flto
TARGET	= duo
OBJS	= duo.o

$(TARGET):	$(OBJS)
		$(CC) -o $(TARGET) $(OBJS)

duo.o:	duo.cpp duo.h timer.h
		$(CC) $(CFLAGS) -c duo.cpp

clean:
		/bin/rm -f *.o $(TARGET)
