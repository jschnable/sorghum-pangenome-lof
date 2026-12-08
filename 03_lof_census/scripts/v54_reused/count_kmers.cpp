// Whole-assembly exact canonical 31-mer counts. Input FASTA may be gzip.
// Counts saturate at 255. Never creates genome indices or touches input files.
#include <zlib.h>
#include <algorithm>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>
int base(char c) {
  switch(c) {case 'A':case 'a':return 0;case 'C':case 'c':return 1;
    case 'G':case 'g':return 2;case 'T':case 't':return 3;default:return -1;}
}
int main(int argc,char** argv) {
 try {
  if(argc<4) throw std::runtime_error("usage: count_kmers query.txt output.bin fasta...");
  std::ifstream q(argv[1]); if(!q) throw std::runtime_error("Cannot read query");
  std::unordered_map<uint64_t,size_t> index; std::string s;
  while(std::getline(q,s)) {if(s.empty()) continue;
    if(s.size()!=31) throw std::runtime_error("Expected 31-mer");
    uint64_t k=0;for(char c:s) {int b=base(c);if(b<0) throw std::runtime_error("Invalid base");k=(k<<2)|b;}
    if(!index.emplace(k,index.size()).second) throw std::runtime_error("Duplicate query");
  }
  std::vector<unsigned char> counts(index.size(),0);
  const uint64_t mask=(uint64_t(1)<<62)-1;
  std::vector<char> buf(1<<20);
  for(int fi=3;fi<argc;++fi) {
    gzFile f=gzopen(argv[fi],"rb");if(!f) throw std::runtime_error("Cannot read FASTA");
    uint64_t forward=0,reverse=0;int valid=0,n;bool header=false,line_start=true;
    while((n=gzread(f,buf.data(),buf.size()))>0) for(int j=0;j<n;++j) {
      char c=buf[j];
      if(line_start&&c=='>') {header=true;valid=0;forward=reverse=0;}
      if(c=='\n'||c=='\r') {line_start=true;header=false;continue;}
      line_start=false;if(header) continue;
      int b=base(c);if(b<0) {valid=0;forward=reverse=0;continue;}
      forward=((forward<<2)|b)&mask;reverse=(reverse>>2)|(uint64_t(3-b)<<60);
      if(valid<31) ++valid;
      if(valid==31) {auto it=index.find(std::min(forward,reverse));if(it!=index.end()&&counts[it->second]<255) ++counts[it->second];}
    }
    if(n<0) throw std::runtime_error("gzip read failure");gzclose(f);
  }
  std::ifstream exists(argv[2]);if(exists.good()) throw std::runtime_error("Output already exists");
  std::ofstream out(argv[2],std::ios::binary);out.write(reinterpret_cast<char*>(counts.data()),counts.size());
  if(!out) throw std::runtime_error("Output write failed");
 } catch(const std::exception& e) {std::cerr<<e.what()<<"\n";return 1;}
 return 0;
}
