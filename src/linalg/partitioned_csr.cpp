#include "toxal/linalg/partitioned_csr.hpp"
#include <algorithm>
#include <cfenv>
#include <cmath>
#include <condition_variable>
#include <exception>
#include <functional>
#include <limits>
#include <mutex>
#include <set>
#include <stdexcept>
#include <thread>
namespace toxal::linalg {
namespace {
constexpr std::size_t max_parts=64,max_workers=32,tile=256;
std::size_t checked_add(std::size_t a,std::size_t b){
 if(a>std::numeric_limits<std::size_t>::max()-b)throw std::length_error("Partitioned CSR size overflow.");
 return a+b;
}
std::size_t checked_mul(std::size_t a,std::size_t b){
 if(b&&a>std::numeric_limits<std::size_t>::max()/b)throw std::length_error("Partitioned CSR size overflow.");
 return a*b;
}
struct Budget {
 std::size_t records{},limit;
 void take(std::size_t n){records=checked_add(records,n);if(records>limit)throw std::length_error("Partitioned CSR logical record budget exceeded.");}
};
// Persistent bounded CPU workers. Three separate barriers (owner stage,
// ghost exchange, local product) using generation completion. Each worker
// only writes disjoint state/output in the active phase.
class Pool {
 std::size_t count_,generation_{},remaining_{};bool stop_{};
 std::mutex mutex_;std::condition_variable wake_,done_;
 std::function<void(std::size_t)> job_;
 std::vector<std::exception_ptr> errors_;
 std::vector<std::jthread> threads_;
 void worker(std::size_t id){
  std::size_t seen=0;
  for(;;){
   std::unique_lock lock(mutex_);wake_.wait(lock,[&]{return stop_||generation_!=seen;});
   if(stop_)return;
   seen=generation_;
   lock.unlock();
   try{
    if(std::fegetround()!=FE_TONEAREST&&std::fesetround(FE_TONEAREST)!=0)throw std::runtime_error("Partition worker rounding unsupported.");
    job_(id);
   }catch(...){errors_[id]=std::current_exception();}
   lock.lock();if(--remaining_==0)done_.notify_one();
  }
 }
 void shutdown(){
  {std::lock_guard lock(mutex_);stop_=true;}wake_.notify_all();
  for(auto& t:threads_)if(t.joinable())t.join();
 }
public:
 explicit Pool(std::size_t n):count_(n),errors_(n){
  if(n>1)try{threads_.reserve(n);for(std::size_t i=0;i<n;++i)threads_.emplace_back([this,i]{worker(i);});}
   catch(...){shutdown();throw;}
 }
 ~Pool(){shutdown();}
 template<class F>void run(F&& f){
  if(count_==1){f(0);return;}
  std::unique_lock lock(mutex_);
  std::fill(errors_.begin(),errors_.end(),nullptr);
  job_=std::forward<F>(f);++generation_;remaining_=count_;wake_.notify_all();
  done_.wait(lock,[&]{return remaining_==0;});
  job_={};for(auto& e:errors_)if(e)std::rethrow_exception(e);
 }
};
struct Ghost {std::size_t target_slot,source_part,source_slot;};
struct Part {
 std::size_t first{},last{};
 std::vector<std::size_t> columns,owned_slots;
 std::vector<Ghost> ghosts;
 CsrMatrix matrix;
 std::vector<double> values;
};
struct Sum {
 long double s{},c{};
 void add(long double v){const auto r=s+v;c+=std::abs(s)>=std::abs(v)?(s-r)+v:(v-r)+s;s=r;}
 long double value()const{return s+c;}
};
double finite_narrow(long double v){
 double d=static_cast<double>(v);if(!std::isfinite(d))throw std::overflow_error("Partitioned CSR reduction exceeds numeric range.");return d;
}
}
struct PartitionedCsrOperator::Impl {
 PartitionedCsrMetrics metrics;std::vector<Part> parts;std::unique_ptr<Pool> pool;std::mutex calls;
 Impl(const CsrMatrix&A,std::span<const std::size_t>b,std::size_t workers,std::size_t limit){
  const auto n=A.rows();
  if(n==0||A.columns()!=n||b.size()<2||b.size()>max_parts+1||b.front()!=0||b.back()!=n||
     workers==0||workers>max_workers||limit==0)throw std::invalid_argument("Invalid partitioned CSR dimensions, workers or budget.");
  for(std::size_t i=1;i<b.size();++i)if(b[i]<=b[i-1])throw std::invalid_argument("Partition boundaries must be strictly increasing.");
  Budget budget{0,limit};budget.take(n);budget.take(A.non_zeros());
  metrics.partitions=b.size()-1;metrics.workers=std::min(workers,metrics.partitions);metrics.rows=n;metrics.coefficients=A.non_zeros();
  metrics.owned_values=n;parts.resize(metrics.partitions);
  std::vector<std::vector<Triplet>> entries(parts.size());
  std::size_t part=0;
  A.for_each_nonzero([&](std::size_t i,std::size_t j,double v){
   if(!std::isfinite(v))throw std::invalid_argument("Partitioned CSR coefficient not finite.");
   while(i>=b[part+1])++part;entries[part].push_back({i-b[part],j,v});
  });
  const auto owner=[&](std::size_t j){return static_cast<std::size_t>(std::upper_bound(b.begin(),b.end(),j)-b.begin()-1);};
  for(std::size_t k=0;k<parts.size();++k){
   auto& p=parts[k];p.first=b[k];p.last=b[k+1];const auto rows=p.last-p.first;
   p.columns.reserve(checked_add(rows,entries[k].size()));
   for(std::size_t j=p.first;j<p.last;++j)p.columns.push_back(j);
   for(const auto&e:entries[k])p.columns.push_back(e.column);
   std::sort(p.columns.begin(),p.columns.end());p.columns.erase(std::unique(p.columns.begin(),p.columns.end()),p.columns.end());
   budget.take(p.columns.size());budget.take(rows);budget.take(rows+1);budget.take(p.columns.size()-rows);
   p.values.resize(p.columns.size());p.owned_slots.reserve(rows);
   for(std::size_t j=0;j<p.columns.size();++j)if(owner(p.columns[j])==k)p.owned_slots.push_back(j);
   // Sorted global column map preserves canonical original row order.
   for(auto&e:entries[k])e.column=static_cast<std::size_t>(std::lower_bound(p.columns.begin(),p.columns.end(),e.column)-p.columns.begin());
   p.matrix=CsrMatrix::from_triplets(rows,p.columns.size(),entries[k]);
   if(p.matrix.non_zeros()!=entries[k].size())throw std::logic_error("Local CSR canonical coefficient mismatch.");
   metrics.max_partition_rows=std::max(metrics.max_partition_rows,rows);
   metrics.max_partition_coefficients=std::max(metrics.max_partition_coefficients,entries[k].size());
  }
  std::set<std::pair<std::size_t,std::size_t>> peers;
  for(std::size_t k=0;k<parts.size();++k){auto&p=parts[k];
   for(std::size_t i=0;i<p.columns.size();++i){const auto global=p.columns[i],src=owner(global);if(src==k)continue;
    const auto slot=parts[src].owned_slots[global-parts[src].first];p.ghosts.push_back({i,src,slot});peers.emplace(src,k);
   }
   metrics.ghost_values=checked_add(metrics.ghost_values,p.ghosts.size());metrics.max_partition_ghosts=std::max(metrics.max_partition_ghosts,p.ghosts.size());
  }
  metrics.neighbor_pairs=peers.size();metrics.logical_ghost_bytes_per_apply=checked_mul(metrics.ghost_values,sizeof(double));
  // Explicit payload counts only: CSR coefficients/indices/row offsets,
  // local global-column maps/values, owned slots and ghost triplets.
  const auto local=checked_add(n,metrics.ghost_values);
  std::size_t indices=checked_add(A.non_zeros(),checked_add(n,parts.size()));
  indices=checked_add(indices,checked_add(local,n));indices=checked_add(indices,checked_mul(3,metrics.ghost_values));
  metrics.logical_persistent_payload_bytes=checked_add(checked_mul(indices,sizeof(std::size_t)),checked_mul(checked_add(A.non_zeros(),local),sizeof(double)));
  pool=std::make_unique<Pool>(metrics.workers);
 }
 PartitionedCsrProduct apply(std::span<const double>x){
  std::lock_guard lock(calls);if(x.size()!=metrics.rows||std::fegetround()!=FE_TONEAREST)throw std::invalid_argument("Partitioned CSR input size or rounding unsupported.");
  for(double v:x)if(!std::isfinite(v))throw std::invalid_argument("Partitioned CSR input must be finite.");
  const auto workers=metrics.workers;
  pool->run([&](std::size_t w){for(std::size_t i=w;i<parts.size();i+=workers){auto&p=parts[i];
   for(std::size_t j=0;j<p.owned_slots.size();++j)p.values[p.owned_slots[j]]=x[p.first+j];
  }});
  pool->run([&](std::size_t w){for(std::size_t i=w;i<parts.size();i+=workers){auto&p=parts[i];
   for(auto g:p.ghosts)p.values[g.target_slot]=parts[g.source_part].values[g.source_slot];
  }});
  PartitionedCsrProduct result;result.values.resize(metrics.rows);
  pool->run([&](std::size_t w){for(std::size_t i=w;i<parts.size();i+=workers){auto&p=parts[i];
   const auto y=p.matrix.multiply(p.values);std::copy(y.begin(),y.end(),result.values.begin()+static_cast<std::ptrdiff_t>(p.first));
  }});
  const auto tiles=(metrics.rows-1)/tile+1;std::vector<Sum> xy(tiles),yy(tiles);
  pool->run([&](std::size_t w){for(std::size_t t=w;t<tiles;t+=workers){
   const auto first=t*tile,last=std::min(metrics.rows,first+tile);
   for(std::size_t i=first;i<last;++i){
    const auto v=result.values[i];if(!std::isfinite(v))throw std::overflow_error("Partitioned CSR output not finite.");
    xy[t].add(static_cast<long double>(x[i])*v);yy[t].add(static_cast<long double>(v)*v);
   }
  }});
  Sum a,b;for(std::size_t i=0;i<tiles;++i){a.add(xy[i].value());b.add(yy[i].value());}
  result.input_output_dot=finite_narrow(a.value());result.output_l2_norm=finite_narrow(std::sqrt(b.value()));return result;
 }
};
PartitionedCsrOperator::PartitionedCsrOperator(const CsrMatrix&A,std::span<const std::size_t>b,std::size_t w,std::size_t limit):impl_(std::make_unique<Impl>(A,b,w,limit)){}
PartitionedCsrOperator::~PartitionedCsrOperator()=default;
const PartitionedCsrMetrics& PartitionedCsrOperator::metrics()const noexcept{return impl_->metrics;}
PartitionedCsrProduct PartitionedCsrOperator::apply(std::span<const double>x){return impl_->apply(x);}
std::vector<std::size_t> contiguous_partition_boundaries(std::size_t n,std::size_t parts){
 if(n==0||parts==0||parts>n||parts>max_parts)throw std::invalid_argument("Invalid contiguous partition request.");
 std::vector<std::size_t>b(parts+1);for(std::size_t i=1;i<=parts;++i)b[i]=i*(n/parts)+std::min(i,n%parts);
 return b;
}
}
