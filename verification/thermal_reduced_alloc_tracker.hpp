#pragma once
#include <algorithm>
#include <cstddef>
#include <cstdlib>
#include <limits>
#include <new>
#include <stdexcept>
// Single-threaded allocation-request accounting for default C++ new/new[].
// Excludes allocator metadata, RSS, and explicit malloc/overaligned requests.
namespace alloc {
struct alignas(std::max_align_t) Header { std::size_t n; bool tracked; };
struct Stats{std::size_t peak{},largest{},requests{};};
bool enabled=false;std::size_t live=0;Stats stats{};
void start(){if(live!=0)throw std::logic_error("tracked allocation leaked into next measurement");stats={};enabled=true;}
Stats stop(){enabled=false;return stats;}
void* get(std::size_t n){
 if(n>std::numeric_limits<std::size_t>::max()-sizeof(Header))throw std::bad_alloc();
 auto*h=static_cast<Header*>(std::malloc(sizeof(Header)+std::max(n,std::size_t(1))));
 if(!h)throw std::bad_alloc();
 h->n=n;h->tracked=enabled;
 if(enabled){live+=n;stats.peak=std::max(stats.peak,live);stats.largest=std::max(stats.largest,n);++stats.requests;}
 return h+1;
}
void put(void*p)noexcept{if(!p)return;auto*h=static_cast<Header*>(p)-1;if(h->tracked)live-=h->n;std::free(h);}
}
void* operator new(std::size_t n){return alloc::get(n);}
void* operator new[](std::size_t n){return alloc::get(n);}
void operator delete(void*p)noexcept{alloc::put(p);}
void operator delete[](void*p)noexcept{alloc::put(p);}
void operator delete(void*p,std::size_t)noexcept{alloc::put(p);}
void operator delete[](void*p,std::size_t)noexcept{alloc::put(p);}

