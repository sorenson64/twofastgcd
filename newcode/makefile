src = util.h misc.h cmp.h copy.h add.h mult.h div.h io.h bit.h
test.exe : test.cpp ep.h ep.obj
	tcc test.cpp ep.obj
ep.obj : ep.cpp ep.h $(src)
	tcc -c ep.cpp
