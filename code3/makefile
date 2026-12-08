INC= Timer.h util.h td.h gcd.h
JSALGS= builtin.h euclid.h lreuclid.h binary.h rskary.h kary.h ljac.h lskary.h
CCFLAGS= -O2 -Wno-deprecated -I/usr/local/include/ntl/ -L/usr/local/lib
LIBS= /usr/local/lib/ntl.a -lgmp -lm
timeit: timeit.c ${INC} ${JSALGS} ${NTL}
	g++ ${CCFLAGS} timeit.c -o timeit ${LIBS} 
testit: test.c ${INC} ${JSALGS} ${NTL}
	g++ ${CCFLAGS} test.c -o testit ${LIBS}
