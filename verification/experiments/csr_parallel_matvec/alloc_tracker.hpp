#pragma once
#include <atomic>
#include <cstddef>
#include <cstdlib>
#include <limits>
#include <new>
#include <stdexcept>
// Atomic default C++ allocation request accounting. Excludes OS thread
// stacks, malloc metadata, RSS and aligned allocations.
namespace alloc {
struct alignas(std::max_align_t) Header{std::size_t n;bool tracked;};
struct Stats{std::size_t peak{},largest{},requests{};};
std::atomic<bool> enabled{false};
std::atomic<std::size_t> live{0},peak{0},largest{0},requests{0};
inline void update_max(std::atomic<std::size_t>& value,std::size_t x){
 auto old=value.load(std::memory_order_relaxed);
 while(old<x&&!value.compare_exchange_weak(old,x,std::memory_order_relaxed)){}
}
inline void start(){
 if(live.load()!=0)throw std::logic_error("allocation still live at next measurement");
 peak=0;largest=0;requests=0;enabled=true;
}
inline Stats stop(){enabled=false;return {peak.load(),largest.load(),requests.load()};}
inline void* get(std::size_t n){
 if(n>std::numeric_limits<std::size_t>::max()-sizeof(Header))throw std::bad_alloc();
 auto*h=static_cast<Header*>(std::malloc(sizeof(Header)+(n?n:1)));
 if(!h)throw std::bad_alloc();
 h->n=n;h->tracked=enabled.load();
 if(h->tracked){update_max(peak,live.fetch_add(n)+n);update_max(largest,n);requests.fetch_add(1);}
 return h+1;
}
inline void put(void*p)noexcept{if(!p)return;auto*h=static_cast<Header*>(p)-1;if(h->tracked)live.fetch_sub(h->n);std::free(h);}
}
void* operator new(std::size_t n){return alloc::get(n);}
void* operator new[](std::size_t n){return alloc::get(n);}
void operator delete(void*p)noexcept{alloc::put(p);}
void operator delete[](void*p)noexcept{alloc::put(p);}
void operator delete(void*p,std::size_t)noexcept{alloc::put(p);}
void operator delete[](void*p,std::size_t)noexcept{alloc::put(p);}
