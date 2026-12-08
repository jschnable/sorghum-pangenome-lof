// r6 whitelist recount: exact canonical 31-mer counts of a fixed k-mer list in FASTQ read on stdin.
// usage: count_kmers_fq kmers.txt out.bin out.json < reads.fq
// kmers.txt: one 31-mer per line (the panel design's kmers.txt); out.bin: one uint8 count per list k-mer, in list order,
// saturating at 255; out.json: reads, bases, k-mers checked and hits. Writes <out>.part files and renames them at the end.
#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

static int base(char c) {
  switch(c) {case 'A':case 'a':return 0;case 'C':case 'c':return 1;
    case 'G':case 'g':return 2;case 'T':case 't':return 3;default:return -1;}
}
static uint64_t mix(uint64_t x) {   // splitmix64 finalizer: spreads canonical keys evenly over buckets
  x^=x>>30;x*=0xbf58476d1ce4e5b9ULL;x^=x>>27;x*=0x94d049bb133111ebULL;return x^(x>>31);
}
static const int BITS=24;

int main(int argc,char** argv) {
 try {
  if(argc!=4) throw std::runtime_error("usage: count_kmers_fq kmers.txt out.bin out.json < reads.fq");
  std::ifstream q(argv[1]); if(!q) throw std::runtime_error("Cannot read k-mer list");
  std::vector<uint64_t> keys; std::string s;
  while(std::getline(q,s)) {if(s.empty()) continue;
    if(s.size()!=31) throw std::runtime_error("Expected 31-mer");
    uint64_t k=0;for(char c:s) {int b=base(c);if(b<0) throw std::runtime_error("Invalid base");k=(k<<2)|b;}
    keys.push_back(k);
  }
  // bucketed sorted index: bucket = top BITS of mix(key); within a bucket, (key, list index) sorted by key
  const size_t nb=size_t(1)<<BITS; std::vector<uint32_t> off(nb+1,0);
  for(uint64_t k:keys) ++off[(mix(k)>>(64-BITS))+1];
  for(size_t b=0;b<nb;++b) off[b+1]+=off[b];
  std::vector<uint64_t> sk(keys.size()); std::vector<uint32_t> si(keys.size()); std::vector<uint32_t> fill(off.begin(),off.end()-1);
  for(uint32_t i=0;i<keys.size();++i) {size_t b=mix(keys[i])>>(64-BITS); sk[fill[b]]=keys[i]; si[fill[b]++]=i;}
  for(size_t b=0;b<nb;++b) {
    std::vector<std::pair<uint64_t,uint32_t>> v; for(uint32_t j=off[b];j<off[b+1];++j) v.emplace_back(sk[j],si[j]);
    std::sort(v.begin(),v.end());
    for(size_t j=0;j<v.size();++j) {
      if(j&&v[j].first==v[j-1].first) throw std::runtime_error("Duplicate k-mer in list");
      sk[off[b]+j]=v[j].first; si[off[b]+j]=v[j].second;
    }
  }
  std::vector<unsigned char> counts(keys.size(),0);
  const uint64_t mask=(uint64_t(1)<<62)-1;
  uint64_t reads=0,bases=0,checked=0,hits=0,line=0;
  std::ios::sync_with_stdio(false); std::vector<char> ibuf(1<<24); std::cin.rdbuf()->pubsetbuf(ibuf.data(),ibuf.size());
  while(std::getline(std::cin,s)) {
    if((line++&3)!=1) continue;   // FASTQ: sequence is line 2 of each 4-line record
    ++reads; bases+=s.size();
    uint64_t fw=0,rv=0; int valid=0;
    for(char c:s) {
      int b=base(c); if(b<0) {valid=0;fw=rv=0;continue;}
      fw=((fw<<2)|b)&mask; rv=(rv>>2)|(uint64_t(3-b)<<60);
      if(valid<31) ++valid;
      if(valid==31) {
        uint64_t k=std::min(fw,rv); size_t bk=mix(k)>>(64-BITS); ++checked;
        for(uint32_t j=off[bk];j<off[bk+1];++j) if(sk[j]==k) {if(counts[si[j]]<255) ++counts[si[j]]; ++hits; break;}
      }
    }
  }
  if(line%4) throw std::runtime_error("Truncated FASTQ input");
  std::string bin=std::string(argv[2])+".part", js=std::string(argv[3])+".part";
  FILE* f=fopen(bin.c_str(),"wb"); if(!f||fwrite(counts.data(),1,counts.size(),f)!=counts.size()||fclose(f)) throw std::runtime_error("Cannot write counts");
  FILE* g=fopen(js.c_str(),"w"); if(!g) throw std::runtime_error("Cannot write json");
  fprintf(g,"{\"n_kmers\":%zu,\"reads\":%llu,\"bases\":%llu,\"kmers_checked\":%llu,\"hits\":%llu}\n",keys.size(),
          (unsigned long long)reads,(unsigned long long)bases,(unsigned long long)checked,(unsigned long long)hits);
  if(fclose(g)) throw std::runtime_error("Cannot write json");
  if(rename(bin.c_str(),argv[2])||rename(js.c_str(),argv[3])) throw std::runtime_error("Cannot rename outputs");
  return 0;
 } catch(const std::exception& e) {std::cerr<<"count_kmers_fq: "<<e.what()<<"\n"; return 1;}
}
