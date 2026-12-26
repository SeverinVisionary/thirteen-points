// Rewrites a list of patterns in the canonical form of search.cpp, to compare lists of the two programs:  canon < list | sort | sha256sum
#define main main_of_grow
#include "search.cpp"
#undef main
int main(){ string l; int id[M];iota(id,id+M,0); while(getline(cin,l)){load(l);canon(id,w.n);puts(show().c_str());} }
