// Hierarchical Qualtran netlist -> kickmix v2 binary stream.
// Only expansion runs here. Simulation is performed by the official kickmix package.
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>
#include <algorithm>
#include <cstdint>
#include <fstream>
#include <map>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>
namespace py=pybind11;
using V=std::vector<uint32_t>;
struct Call {size_t child; V args, outs;};
struct Program {std::string name,kind; size_t nin,nout,slots; int hash_scope=0; V data,outputs; std::vector<Call> calls;};
struct Pool {
    V available; uint32_t size=0;
    uint32_t get(){if(available.empty()) return size++; auto q=available.back();available.pop_back();return q;}
    void put(uint32_t q){available.push_back(q);}
};
struct Emitter {
    std::vector<uint8_t> ops;
    V q30,q31,q32,q20,q21,q10,bt,bc;
    Pool qp,bp;
    uint64_t t_count=0,replaced=0,eligible=0,ccx_and=0,ccx_general=0,unique_hashes=0,wide_sites=0;
    std::map<size_t,uint64_t> widths,ranks;
    int k,min_controls;
    std::mt19937_64 rng;
    std::vector<Program> programs;
    Emitter(int k,uint64_t seed,int m):k(k),min_controls(m),rng(seed){}
    void emit(uint8_t op,V qs={},int bit=-1,int cond=-1){
        ops.push_back(op);
        switch(qs.size()){
            case 1:q10.push_back(qs[0]);break;
            case 2:q20.push_back(qs[0]);q21.push_back(qs[1]);break;
            case 3:q30.push_back(qs[0]);q31.push_back(qs[1]);q32.push_back(qs[2]);break;
        }
        if(bit>=0)bt.push_back(bit);
        if(cond>=0)bc.push_back(cond);
    }
    uint32_t alloc(){auto q=qp.get();emit(0x12,{q});return q;}
    void release(uint32_t q){emit(0x12,{q});qp.put(q);}
    void x(uint32_t q){emit(0x11,{q});}
    void cx(uint32_t c,uint32_t t){emit(0x21,{c,t});}
    void ccx(uint32_t a,uint32_t b,uint32_t t,bool fresh){emit(0x31,{a,b,t});t_count+=fresh?4:7; if(fresh)++ccx_and;else ++ccx_general;}
    void and_del(uint32_t a,uint32_t b,uint32_t t){
        auto bit=bp.get();emit(0x50,{t},bit);emit(0xA0,{a,b},-1,bit);bp.put(bit);qp.put(t);
    }
    // An exact synthesized gate. These gates are the base of the GKZ construction
    // and are deliberately not recursively approximated.
    void exact(V controls,const V &cvs,uint32_t target,bool fresh,bool phase=false,int cond=-1){
        for(size_t i=0;i<controls.size();i++)if(!cvs[i])x(controls[i]);
        V work;V active=controls;
        while(active.size()>2){
            auto tmp=alloc();ccx(active[0],active[1],tmp,true);work.push_back(tmp);
            active.erase(active.begin(),active.begin()+2);active.insert(active.begin(),tmp);
        }
        if(phase){
            if(active.empty())emit(0x80,{},-1,cond);
            if(active.size()==1)emit(0x90,{active[0]},-1,cond);
            if(active.size()==2)emit(0xA0,active,-1,cond);
        }else{
            if(active.empty())x(target);
            if(active.size()==1)cx(active[0],target);
            if(active.size()==2)ccx(active[0],active[1],target,fresh);
        }
        // The ladder is ((c0 & c1) & c2) & ... .
        for(size_t j=work.size();j-->0;){
            auto a=j?work[j-1]:controls[0];
            auto b=controls[j+1];
            and_del(a,b,work[j]);
        }
        for(size_t i=0;i<controls.size();i++)if(!cvs[i])x(controls[i]);
    }
    using Row=std::vector<uint64_t>;
    using Basis=std::vector<Row>;
    struct Flag {
        V originals,cvs,positive,parity,work;
        Basis basis;
        uint32_t target;
        bool hashed;
    };
    struct StoredFlag {Flag flag; V padding;};
    std::map<uint32_t,StoredFlag> live_flags;
    struct SavedHash {size_t width; Basis basis;};
    std::map<int,std::vector<SavedHash>> paired_hashes;
    int active_scope=0;
    Basis sample(size_t m){
        widths[m]++;eligible++;
        if(int(m)<min_controls)return {};
        ++wide_sites;
        if(k==0)return {};
        replaced++;
        if(active_scope<0){
            auto &saved=paired_hashes.at(-active_scope);
            if(saved.empty() || saved.back().width!=m)throw std::runtime_error("Mismatched hash replay");
            Basis basis=std::move(saved.back().basis);saved.pop_back();
            ranks[basis.size()]++;
            return basis;
        }
        ++unique_hashes;
        size_t words=(m+63)/64;
        Basis pivots(m);
        for(int j=0;j<k;j++){
            Row row(words);for(auto &w:row)w=rng();
            if(m%64)row.back()&=(uint64_t(1)<<(m%64))-1;
            for(size_t bit=0;bit<m;bit++)if((row[bit/64]>>(bit%64))&1){
                if(pivots[bit].empty()){pivots[bit]=row;break;}
                for(size_t w=0;w<words;w++)row[w]^=pivots[bit][w];
            }
        }
        Basis basis;for(auto &r:pivots)if(!r.empty())basis.push_back(std::move(r));
        ranks[basis.size()]++;
        if(active_scope>0)paired_hashes.at(active_scope).push_back({m,basis});
        return basis;
    }
    void apply(const V &controls,const V &cvs,uint32_t target,bool fresh,bool phase,int cond,const Basis &basis){
        if(k==0 || int(controls.size())<min_controls || basis.size()==controls.size()){
            exact(controls,cvs,target,fresh,phase,cond);return;
        }
        // z_i = x_i XOR cv_i. A predicate match means z=0.
        V parity;for(size_t j=0;j<basis.size();j++)parity.push_back(alloc());
        for(size_t i=0;i<controls.size();i++)if(cvs[i])x(controls[i]);
        for(size_t j=0;j<basis.size();j++)for(size_t i=0;i<controls.size();i++)
            if((basis[j][i/64]>>(i%64))&1)cx(controls[i],parity[j]);
        exact(parity,V(parity.size(),0),target,fresh,phase,cond);
        for(size_t j=0;j<basis.size();j++)for(size_t i=0;i<controls.size();i++)
            if((basis[j][i/64]>>(i%64))&1)cx(controls[i],parity[j]);
        for(size_t i=0;i<controls.size();i++)if(cvs[i])x(controls[i]);
        for(auto q:parity)release(q);
    }
    void predicate(const V &controls,const V &cvs,uint32_t target,bool fresh=false,bool phase=false,int cond=-1){
        auto basis=sample(controls.size());apply(controls,cvs,target,fresh,phase,cond,basis);
    }
    void parity_network(const V &c,const V &cvs,const Basis &basis,const V &parity){
        for(size_t i=0;i<c.size();i++)if(cvs[i])x(c[i]);
        for(size_t j=0;j<basis.size();j++)for(size_t i=0;i<c.size();i++)
            if((basis[j][i/64]>>(i%64))&1)cx(c[i],parity[j]);
        for(size_t i=0;i<c.size();i++)if(cvs[i])x(c[i]);
    }
    // Keep the AND ladder across a controlled operation. The same sampled
    // predicate is uncomputed by Clifford HMR fixups, without resampling.
    Flag init_flag(const V &c,const V &cvs){
        Flag f;f.originals=c;f.cvs=cvs;f.basis=sample(c.size());
        f.hashed=k>0 && int(c.size())>=min_controls && f.basis.size()<c.size();
        if(f.hashed){
            for(size_t j=0;j<f.basis.size();j++)f.parity.push_back(alloc());
            parity_network(c,cvs,f.basis,f.parity);
            for(auto q:f.parity)x(q);
            f.positive=f.parity;
        }else{
            f.positive=c;
            for(size_t i=0;i<c.size();i++)if(!cvs[i])x(c[i]);
        }
        V active=f.positive;
        while(active.size()>2){
            auto t=alloc();ccx(active[0],active[1],t,true);f.work.push_back(t);
            active.erase(active.begin(),active.begin()+2);active.insert(active.begin(),t);
        }
        f.target=alloc();
        if(active.empty())x(f.target);
        if(active.size()==1)cx(active[0],f.target);
        if(active.size()==2)ccx(active[0],active[1],f.target,true);
        if(!f.hashed)for(size_t i=0;i<c.size();i++)if(!cvs[i])x(c[i]);
        return f;
    }
    void del_flag(Flag &f){
        if(!f.hashed)for(size_t i=0;i<f.originals.size();i++)if(!f.cvs[i])x(f.originals[i]);
        auto bit=bp.get();emit(0x50,{f.target},bit);
        size_t m=f.positive.size();
        if(m==0)emit(0x80,{},-1,bit);
        if(m==1)emit(0x90,{f.positive[0]},-1,bit);
        if(m>=2)emit(0xA0,{f.work.empty()?f.positive[0]:f.work.back(),f.positive.back()},-1,bit);
        bp.put(bit);qp.put(f.target);
        for(size_t j=f.work.size();j-->0;)and_del(j?f.work[j-1]:f.positive[0],f.positive[j+1],f.work[j]);
        if(f.hashed){
            for(auto q:f.parity)x(q);
            parity_network(f.originals,f.cvs,f.basis,f.parity);
            for(auto q:f.parity)release(q);
        }else for(size_t i=0;i<f.originals.size();i++)if(!f.cvs[i])x(f.originals[i]);
    }
    V run(size_t id,const V &in){
        const auto &p=programs.at(id);
        if(!p.hash_scope || !k)return run_body(p,in);
        if(active_scope)throw std::runtime_error("Unexpected nested hash replay scope");
        const int scope=p.hash_scope;
        if(scope>0 && !paired_hashes.try_emplace(scope).second)
            throw std::runtime_error("Unclosed hash scope");
        active_scope=scope;
        auto out=run_body(p,in);
        active_scope=0;
        if(scope<0){
            if(!paired_hashes.at(-scope).empty())throw std::runtime_error("Unconsumed paired hashes");
            paired_hashes.erase(-scope);
        }
        return out;
    }
    V run_body(const Program &p,const V &in){
        if(in.size()!=p.nin)throw std::runtime_error("Input size mismatch: "+p.name);
        const auto &kind=p.kind;
        if(kind=="multiflag_init"){
            auto flag=init_flag(in,p.data);
            V junk=flag.work,padding;
            while(junk.size()+2<in.size()){auto q=alloc();junk.push_back(q);padding.push_back(q);}
            V out=in;out.insert(out.end(),junk.begin(),junk.end());out.push_back(flag.target);
            live_flags.emplace(flag.target,StoredFlag{std::move(flag),std::move(padding)});
            return out;
        }
        if(kind=="multiflag_del"){
            size_t m=p.data.size();auto it=live_flags.find(in.back());
            if(it==live_flags.end())throw std::runtime_error("Unpaired wide MultiAnd uncompute");
            if(!std::equal(it->second.flag.originals.begin(),it->second.flag.originals.end(),in.begin()))
                throw std::runtime_error("Wide MultiAnd controls changed physical wires");
            del_flag(it->second.flag);
            for(auto q:it->second.padding)release(q);
            live_flags.erase(it);
            return V(in.begin(),in.begin()+m);
        }
        if(kind=="controlled_block"){
            size_t m=p.data.size();V controls(in.begin(),in.begin()+m);
            auto flag=init_flag(controls,p.data);
            V args={flag.target};args.insert(args.end(),in.begin()+m,in.end());
            auto child=run(p.calls.at(0).child,args);
            if(child.empty() || child[0]!=flag.target)throw std::runtime_error("Controlled flag was not preserved");
            del_flag(flag);
            V out=controls;out.insert(out.end(),child.begin()+1,child.end());return out;
        }
        if(kind=="composite"){
            V slots(p.slots);std::copy(in.begin(),in.end(),slots.begin());
            for(const auto &call:p.calls){
                V args;args.reserve(call.args.size());for(auto i:call.args)args.push_back(slots[i]);
                auto out=run(call.child,args);
                if(out.size()!=call.outs.size())throw std::runtime_error("Output size mismatch: "+programs[call.child].name);
                for(size_t j=0;j<out.size();j++)slots[call.outs[j]]=out[j];
            }
            V out;for(auto j:p.outputs)out.push_back(slots[j]);return out;
        }
        if(kind=="identity")return in;
        if(kind=="alloc"){
            V out;for(size_t i=0;i<p.nout;i++){auto q=alloc();if(p.data.at(i))x(q);out.push_back(q);}return out;
        }
        if(kind=="free"){
            for(size_t i=0;i<in.size();i++){if(p.data.at(i))x(in[i]);release(in[i]);}return {};
        }
        if(kind=="x")for(auto q:in)x(q);
        else if(kind=="cx")cx(in.at(0),in.at(1));
        else if(kind=="z")emit(0x10,in);
        else if(kind=="cz")emit(0x20,in);
        else if(kind=="fanout")for(size_t i=1;i<in.size();i++)cx(in[0],in[i]);
        else if(kind=="swap"){
            size_t n=in.size()/2;for(size_t i=0;i<n;i++)emit(0x22,{in[i],in[i+n]});
        }
        else if(kind=="cswap"){
            size_t n=(in.size()-1)/2;
            for(size_t i=0;i<n;i++){
                auto a=in[i+1],b=in[i+1+n];cx(b,a);predicate({in[0],a},{1,1},b);cx(b,a);
            }
        }
        else if(kind=="mcx")predicate(V(in.begin(),in.end()-1),p.data,in.back());
        else if(kind=="and_init"){
            auto t=alloc();predicate(in,p.data,t,true);V out=in;out.push_back(t);return out;
        }
        else if(kind=="and_del"){
            auto bit=bp.get();emit(0x50,{in.back()},bit);
            predicate(V(in.begin(),in.end()-1),p.data,0,false,true,bit);
            bp.put(bit);qp.put(in.back());return V(in.begin(),in.end()-1);
        }
        else if(kind=="equals"){
            size_t n=(in.size()-1)/2;V c(in.begin(),in.begin()+n);
            for(size_t i=0;i<n;i++)cx(in[n+i],in[i]);
            predicate(c,V(n,0),in.back());
            for(size_t i=0;i<n;i++)cx(in[n+i],in[i]);
        }
        else if(kind=="equals_const")predicate(V(in.begin(),in.end()-1),p.data,in.back());
        else if(kind=="qrom_del"){
            size_t nsel=p.data.at(0),rows=p.data.at(1),nt=in.size()-nsel;
            V bits;for(size_t j=0;j<nt;j++){auto bit=bp.get();bits.push_back(bit);emit(0x50,{in[nsel+j]},bit);}
            V sel(in.begin(),in.begin()+nsel);
            for(size_t row=0;row<rows;row++){
                bool any=false;for(size_t j=0;j<nt;j++)any|=p.data.at(2+row*nt+j);
                if(!any)continue;
                V cvs;for(size_t j=0;j<nsel;j++)cvs.push_back((row>>(nsel-1-j))&1);
                auto flag=alloc();auto basis=sample(nsel);
                apply(sel,cvs,flag,true,false,-1,basis);
                for(size_t j=0;j<nt;j++)if(p.data.at(2+row*nt+j))emit(0x90,{flag},-1,bits[j]);
                apply(sel,cvs,flag,false,false,-1,basis);release(flag);
            }
            for(size_t j=0;j<nt;j++){bp.put(bits[j]);qp.put(in[nsel+j]);}
            return sel;
        }
        else throw std::runtime_error("Unknown leaf: "+kind);
        return in;
    }
    template<typename T>void raw(std::ofstream &f,const T &v){f.write(reinterpret_cast<const char*>(&v),sizeof(v));}
    template<typename T>void packet(std::ofstream &f,uint64_t type,const std::vector<T> &v){
        raw(f,type);uint64_t len=v.size()*sizeof(T);raw(f,len);if(len)f.write(reinterpret_cast<const char*>(v.data()),len);
    }
    void save(const std::string &path,const std::map<std::string,V> &regs){
        std::ofstream f(path,std::ios::binary);if(!f)throw std::runtime_error("Cannot open circuit output");
        const uint8_t magic[]={0xd7,0x50,0xc7,0xd5,0xc3,0x29,0xd3,0x26,0xe3,0xcc,0x9f,0x68,0x34,0xf2,0xb8,0xbf};
        f.write(reinterpret_cast<const char*>(magic),16);
        for(uint32_t v:{2u,qp.size,bp.size,uint32_t(regs.size())})raw(f,v);
        for(uint64_t v:{uint64_t(ops.size()),uint64_t(q30.size()),uint64_t(q20.size()),uint64_t(q10.size()),uint64_t(bt.size()),uint64_t(bc.size()),0ull,0ull,0ull})raw(f,v);
        for(const auto &[name,qs]:regs){
            raw(f,uint64_t(0));raw(f,uint64_t(8+name.size()+4*qs.size()));raw(f,uint32_t(name.size()));raw(f,uint32_t(qs.size()));
            f.write(name.data(),name.size());for(auto q:qs)raw(f,q|0x80000000u);
        }
        packet(f,1,ops);packet(f,2,q30);packet(f,3,q31);packet(f,4,q32);
        packet(f,5,q20);packet(f,6,q21);packet(f,7,q10);packet(f,8,bt);packet(f,9,bc);
        packet(f,10,std::vector<uint64_t>{});packet(f,11,std::vector<uint64_t>{0});
        if(!f)throw std::runtime_error("Writing circuit failed");
    }
};

void load_programs(Emitter &e, const py::list &source){
    for(auto item:source){
        auto p=py::cast<py::dict>(item);Program v;
        v.name=py::cast<std::string>(p["name"]);v.kind=py::cast<std::string>(p["kind"]);
        v.nin=py::cast<size_t>(p["nin"]);v.nout=py::cast<size_t>(p["nout"]);v.slots=py::cast<size_t>(p["slots"]);
        if(p.contains("hash_scope"))v.hash_scope=py::cast<int>(p["hash_scope"]);
        v.data=py::cast<V>(p["data"]);v.outputs=py::cast<V>(p["outputs"]);
        for(auto c:py::cast<py::list>(p["ops"])){auto cc=py::cast<py::list>(c);v.calls.push_back({py::cast<size_t>(cc[0]),py::cast<V>(cc[1]),py::cast<V>(cc[2])});}
        e.programs.push_back(std::move(v));
    }
}

py::dict cost(const Emitter &e){
    py::dict r;r["instructions"]=e.ops.size();r["qubits"]=e.qp.size;r["classical_bits"]=e.bp.size;
    r["t_count"]=e.t_count;r["ccx_and"]=e.ccx_and;r["ccx_general"]=e.ccx_general;
    r["original_predicate_sites"]=e.eligible;r["replaced_sites"]=e.replaced;
    r["unique_hashes"]=e.unique_hashes;r["wide_predicate_sites"]=e.wide_sites;
    r["ccx"]=e.ccx_and+e.ccx_general;
    r["hmr"]=std::count(e.ops.begin(),e.ops.end(),0x50);
    r["reset"]=std::count(e.ops.begin(),e.ops.end(),0x12);
    r["conditional_phase"]=std::count_if(e.ops.begin(),e.ops.end(),
        [](uint8_t op){return op==0x80 || op==0x90 || op==0xA0;});
    r["control_count_histogram"]=e.widths;r["hash_rank_histogram"]=e.ranks;
    return r;
}

py::dict expand(py::list source,size_t root,int k,uint64_t seed,int min_controls,const std::string &path,
                py::dict input_sizes,py::dict output_sizes,bool stable_layout=false){
    Emitter e(k,seed,min_controls);
    load_programs(e,source);
    V input;std::map<std::string,V> inregs,outregs,allregs;
    for(auto [name,size]:input_sizes){V qs;for(int j=0;j<py::cast<int>(size);j++){auto q=e.qp.get();qs.push_back(q);input.push_back(q);}inregs[py::cast<std::string>(name)]=qs;}
    if(stable_layout)e.qp.size+=512; // 32 global 16-bit scalar windows
    V output;
    {
        py::gil_scoped_release release;
        output=e.run(root,input);
        if(!e.live_flags.empty() || !e.paired_hashes.empty())throw std::runtime_error("Unclosed predicate scope");
        if(stable_layout){
            if(output.size()!=input.size())throw std::runtime_error("Stable layout requires the same input and output sizes");
            for(size_t j=0;j<input.size();j++){
                const auto from=output[j],to=input[j];
                if(from==to)continue;
                e.emit(0x22,{from,to});
                // A later output may still live on the other side of this swap.
                for(size_t q=j+1;q<output.size();q++)if(output[q]==to)output[q]=from;
                output[j]=to;
            }
        }
    }
    size_t offset=0;
    for(auto [name,size]:output_sizes){auto n=py::cast<int>(size);outregs[py::cast<std::string>(name)]=V(output.begin()+offset,output.begin()+offset+n);offset+=n;}
    for(auto [key,qs]:inregs)allregs["input_"+key]=qs;
    for(auto [key,qs]:outregs)allregs["output_"+key]=qs;
    {py::gil_scoped_release release;e.save(path,allregs);}
    py::dict r=cost(e);r["inputs"]=inregs;r["outputs"]=outregs;
    return r;
}
// Exact, XOR-style QROM. Each prefix is computed once and erased by HMR
// with its phase correction. Use the same circuit on either side of ECAdd.
void emit_lookup(Emitter &e,const std::string &table,const V &address,const V &target,
                 size_t depth,size_t row,uint32_t parent){
    const auto bit=address[address.size()-1-depth];
    for(uint32_t value=0;value<2;value++){
        if(value==0)e.x(bit);
        const auto flag=depth ? e.qp.get() : bit;
        if(depth)e.ccx(parent,bit,flag,true);
        const auto next=2*row+value;
        if(depth+1<address.size())emit_lookup(e,table,address,target,depth+1,next,flag);
        else{
            const auto start=next*(target.size()/8);
            for(size_t byte=0;byte<target.size()/8;byte++){
                const auto data=static_cast<uint8_t>(table[start+byte]);
                for(int i=0;i<8;i++)if(data&(128u>>i))e.cx(flag,target[8*byte+i]);
            }
        }
        if(depth)e.and_del(parent,bit,flag);
        if(value==0)e.x(bit);
    }
}

py::dict expand_lookup(const std::string &table,const V &address,const V &target,uint32_t reserved,
                       const std::string &path){
    if(address.empty() || address.size()>16 || target.empty() || target.size()%8 ||
       table.size()!=(size_t(1)<<address.size())*(target.size()/8))
        throw std::runtime_error("Invalid point lookup geometry");
    V wires=address;wires.insert(wires.end(),target.begin(),target.end());
    std::sort(wires.begin(),wires.end());
    if(wires.back()>=reserved || std::adjacent_find(wires.begin(),wires.end())!=wires.end())
        throw std::runtime_error("Overlapping or unreserved point lookup registers");
    Emitter e(0,0,256);e.qp.size=reserved;
    {
        py::gil_scoped_release release;
        emit_lookup(e,table,address,target,0,0,0);
        e.save(path,{{"selection",address},{"target",target}});
    }
    return cost(e);
}

PYBIND11_MODULE(_semantic_native,m){
    m.def("expand",&expand,py::arg("source"),py::arg("root"),py::arg("k"),py::arg("seed"),
          py::arg("min_controls"),py::arg("path"),py::arg("input_sizes"),py::arg("output_sizes"),
          py::arg("stable_layout")=false);
    m.def("expand_lookup",&expand_lookup);
}
