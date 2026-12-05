# Makefile for validating validate results
# Sharlee Climer
# October 2024


CC	= g++
CFLAGS 	= -O3 -march=native -flto
TARGET	= validate
OBJS	= validate.o normalize.o

$(TARGET):	$(OBJS)
		$(CC) -o $(TARGET) $(OBJS)
   
normalize.o:  normalize.cpp normalize.h
		$(CC) $(CFLAGS) -c normalize.cpp

validate.o:	validate.cpp validate.h timer.h
		$(CC) $(CFLAGS) -c validate.cpp

clean:
		/bin/rm -f *.o $(TARGET)
