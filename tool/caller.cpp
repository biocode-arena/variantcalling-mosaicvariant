#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <string>
#include <unordered_map>
#include <vector>
#include <limits>
using namespace std;
typedef FILE* gzFile;
static bool readn(gzFile f,void *p,size_t n) { auto c=(char*)p; while(n){int z=fread(c,1,(unsigned)min(n,(size_t)(1<<29)),f); if(z<=0)return false; c+=z;n-=z;}return true; }
static uint32_t u32(const void*p){uint32_t x;memcpy(&x,p,4);return x;}
static int32_t i32(const void*p){int32_t x;memcpy(&x,p,4);return x;}
static string reference(const char* path){ifstream f(path);if(!f){cerr<<"cannot open reference\n";exit(1);}string line,s;bool yes=false;while(getline(f,line)){if(line.size()&&line[0]=='>'){if(yes)break;yes=(line.substr(1,5)=="chr20" && (line.size()==6 || isspace(line[6])));continue;}if(yes){for(char c:line)if(!isspace(c))s+=toupper((unsigned char)c);}}if(s.empty()){cerr<<"missing chr20\n";exit(1);}return s;}
struct Pile {uint16_t n[4]={0,0,0,0};};
struct Key {int p; string alt; bool operator==(Key const& k)const{return p==k.p&&alt==k.alt;}};
struct Hash {size_t operator()(Key const& k)const{return hash<string>()(k.alt) ^ (uint64_t(k.p)*0x9e3779b97f4a7c15ULL);}};
struct Ev {uint16_t n=0; uint16_t forward=0;};
struct Call {int p;string ref,alt,gt;};
static int bcode(char c){switch(c){case 'A':return 0;case 'C':return 1;case 'G':return 2;case 'T':return 3;default:return -1;}}
static const char* nt="ACGT";
static void normalize(int &p, string &s, string const& ref){while(p>0 && !s.empty() && ref[p]==s.back()){char c=s.back();s.pop_back();s.insert(s.begin(),c);--p;}}
static pair<string,double> genotype(int ref,int a,int b, double e, double penalty){
 double best=-1e300; int bi=0,bj=0;int cnt[3]={ref,a,b};
 for(int i=0;i<3;i++)for(int j=i;j<3;j++) {if((i==2||j==2)&&b==0)continue; double l=0; for(int k=0;k<3;k++){double prob=(i==k?0.5:0)+(j==k?0.5:0);prob=prob*(1-e)+(1-prob)*e/2; l+=cnt[k]*log(max(prob,1e-9));} if(i||j)l-=penalty; if(i!=j&&i&&j)l-=1.0; if(l>best){best=l;bi=i;bj=j;}}
 return {to_string(bi)+"/"+to_string(bj),best};
}
int main(int argc,char**argv){if(argc<4){cerr<<"usage: caller bam ref out\n";return 1;}string ref=reference(argv[2]);vector<Pile> pile(ref.size());unordered_map<Key,Ev,Hash> indels; indels.reserve(1000000);
 gzFile f=stdin; char magic[4];uint32_t n;if(!readn(f,magic,4)||memcmp(magic,"BAM\1",4)||!readn(f,&n,4)){cerr<<"invalid BAM\n";return 1;}string header(n,'\0');if(!readn(f,header.data(),n)||!readn(f,&n,4))return 1;int tid=-1;for(unsigned i=0;i<n;i++){uint32_t l,len;if(!readn(f,&l,4)||l>1000000)return 1;string name(l,'\0');if(!readn(f,name.data(),l)||!readn(f,&len,4))return 1;if(string(name.c_str())=="chr20")tid=i;}if(tid<0){cerr<<"missing chr20 BAM\n";return 1;}
 string platform="ILLUMINA";size_t st=0;while(st<header.size()){size_t end=header.find('\n',st);if(end==string::npos)end=header.size();string line=header.substr(st,end-st);if(line.rfind("@RG\t",0)==0){auto q=line.find("\tPL:");if(q!=string::npos){auto e=line.find('\t',q+4);platform=line.substr(q+4,e==string::npos?string::npos:e-q-4);break;}}st=end+1;}bool ont=platform=="ONT", hifi=platform=="PACBIO", lr=ont||hifi;cerr<<"platform "<<platform<<"\n";
 vector<uint8_t> rec;uint32_t bs;long long nr=0; while(readn(f,&bs,4)){if(bs<32||bs>100000000){cerr<<"bad BAM record size\n";return 1;}rec.resize(bs);if(!readn(f,rec.data(),bs)){cerr<<"truncated BAM\n";return 1;}const uint8_t *d=rec.data();int32_t rid=i32(d),pos=i32(d+4),ls=i32(d+16);uint32_t bmn=u32(d+8),fn=u32(d+12);int name=bmn&255,mapq=(bmn>>8)&255,nc=fn&65535,flag=fn>>16;if(rid!=tid||pos<0||ls<0||(flag&(0x4|0x100|0x400))||(!lr&&(flag&0x800))||mapq<5)continue;size_t off=32+name;if(off+4ULL*nc+(ls+1ULL)/2+ls>bs)continue;const uint8_t*cig=d+off,*seq=cig+4*nc,*qual=seq+(ls+1)/2;int rp=pos,qp=0,rend=pos;if(lr){for(int ci=0;ci<nc;ci++){uint32_t cv=u32(cig+4*ci);int co=cv&15;if(co==0||co==2||co==3||co==7||co==8)rend+=cv>>4;}}auto base=[&](int q)->char{if(q<0||q>=ls)return 'N';int v=(seq[q/2]>>(q%2?0:4))&15;static const char t[]="=ACMGRSVTWYHKDBN";return t[v];};
 for(int ci=0;ci<nc;ci++){uint32_t c=u32(cig+4*ci);int op=c&15,len=c>>4;if(len<=0)continue;
 if(op==0||op==7||op==8){int maxlen=min(len,min(ls-qp,(int)ref.size()-rp));if(rp>=0&&maxlen>0)for(int j=0;j<maxlen;j++){int q=qp+j;if(lr&&(rp+j<pos+5||rp+j>=rend-5))continue;if(qual[q]<(ont?8:12))continue;int b=bcode(base(q));if(b>=0){auto&v=pile[rp+j].n[b];if(v<65535)v++;}}rp+=len;qp+=len;}
 else if(op==1||op==2){int anchor=rp-1;if((!lr||(anchor>=pos+5&&rp+(op==2?len:0)<rend-5)) && anchor>=0 && anchor<(int)ref.size() && len<=80 && qp>=2 && qp+2<ls && qual[qp-1]>=(ont?7:12) && qual[qp]>=(ont?7:12)) {string s;if(op==1){if(qp+len<=ls){s.reserve(len);for(int j=0;j<len;j++)s+=base(qp+j);}}else if(rp+len<=(int)ref.size())s=ref.substr(rp,len);if(!s.empty()&&s.find_first_not_of("ACGT")==string::npos){normalize(anchor,s,ref);string key;key.reserve(s.size()+1);key+=op==1?'I':'D';key+=s;Ev &v=indels[{anchor,key}];if(v.n<65535)v.n++;if(!(flag&16)&&v.forward<65535)v.forward++;}}
 if(op==1)qp+=len;else rp+=len;}
 else if(op==3)rp+=len;else if(op==4)qp+=len;
 }nr++;}cerr<<"reads "<<nr<<" distinct indels "<<indels.size()<<"\n";
 vector<Call> calls;calls.reserve(ref.size()/500);for(int p=0;p<(int)ref.size();p++){int r=bcode(ref[p]);if(r<0)continue;int* unused=nullptr;(void)unused;int total=0;for(int b=0;b<4;b++)total+=pile[p].n[b];if(total<3)continue;array<int,3> alt;int z=0;for(int b=0;b<4;b++)if(b!=r)alt[z++]=b;sort(alt.begin(),alt.end(),[&](int a,int b){return pile[p].n[a]>pile[p].n[b];});int a=alt[0],b=alt[1],na=pile[p].n[a],nb=pile[p].n[b],rr=pile[p].n[r];if(na<2||na<total*(ont?0.14:0.12))continue;auto gt=genotype(rr,na,nb,ont?0.035:(hifi?0.008:0.008),4.0).first;if(gt=="0/0")continue;string al(1,nt[a]);if(gt.find('2')!=string::npos){al+=',';al+=nt[b];}calls.push_back({p,string(1,ref[p]),al,gt});}
 for(auto &it:indels){int p=it.first.p;string const&k=it.first.alt;int ac=it.second.n;if(ac<2||p<0||p>=(int)ref.size())continue;int depth=0;for(auto x:pile[p].n)depth+=x;depth=max(depth,ac);if(depth<3||ac<depth*(ont?0.18:0.12))continue;if(getenv("CALL_DIAG")) cerr<<"INDEL "<<p<<" "<<k<<" "<<ac<<" "<<depth<<"\n";auto gt=genotype(max(0,depth-ac),ac,0,ont?0.07:(hifi?0.015:0.012),2.0).first;if(gt=="0/0")continue;string rs(1,ref[p]),as=rs;if(k[0]=='I')as+=k.substr(1);else rs+=k.substr(1);if(p+(int)rs.size()>(int)ref.size()||ref.compare(p,rs.size(),rs))continue;calls.push_back({p,rs,as,gt});}
 sort(calls.begin(),calls.end(),[](auto const&a,auto const&b){if(a.p!=b.p)return a.p<b.p;if(a.ref!=b.ref)return a.ref<b.ref;return a.alt<b.alt;});ofstream out(argv[3]);if(!out){cerr<<"cannot open output\n";return 1;}out<<"##fileformat=VCFv4.2\n##contig=<ID=chr20,length="<<ref.size()<<">\n##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE\n";for(auto &v:calls)out<<"chr20\t"<<v.p+1<<"\t.\t"<<v.ref<<"\t"<<v.alt<<"\t.\tPASS\t.\tGT\t"<<v.gt<<'\n';if(calls.empty())out<<"chr20\t1\t.\t"<<ref[0]<<"\t.\t.\tPASS\t.\tGT\t0/0\n";cerr<<"calls "<<calls.size()<<"\n";return out?0:1;}
