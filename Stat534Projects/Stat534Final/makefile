RND_LSTDFLG = -lstdc++ -lm -lgsl -lgslcblas
RND_INCLUDE = -I/usr/include/
RND_LIB = -L/usr/lib/
RND_OBJS = rnd

all:	${RND_OBJS}
	rm -f *.o

main.o: main.cpp
	mpic++ -g -c main.cpp -o main.o

rnd: main.o
	mpic++ main.o -o rnd ${RND_LIB} ${RND_LSTDFLG}

clean:
	rm -f *.o
	rm -f ${RND_OBJS}