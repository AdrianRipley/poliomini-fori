// righe_sim.cpp: righe_par.cpp con riduzione per simmetria (gruppo D4 del quadrato).
// Compilare con g++ -O3 -std=c++17 -pthread righe_sim.cpp -o /tmp/righe_sim
// Uso: righe_sim H nmin nmax [T]   (T thread, predefinito 1)
// Idea: le foglie del DAG sono le figure fisse con w<=r; la trasposta di una foglia con
// w<r non e' una foglia ed e' contata due volte (peso 2). Il numero c(X) di compagne
// trovate da ricostruisci e' invariante per le 8 simmetrie g (g lineare: D(gY)=g(D(Y)),
// e buchi, regolarita', connessione, riquadro w x r ⇒ g manda le compagne di X in quelle di gX).
// Quindi pairs = somma su TUTTE le figure fisse (ogni orientazione) di c = somma sulle
// orbite O di |O| c(rappresentante). Ricostruiamo solo se la foglia e' il rappresentante
// canonico: minima (righe in ordine lessicografico) fra le immagini con le stesse dimensioni
// w x r (gruppo di Klein {id, rifl. x, rifl. y, rot 180} se w<r; tutto D4 se w=r).
// Le immagini con dimensioni scambiate (w>r) non sono foglie: le copre il peso 2 /
// il fattore |O|. |O| = 8/|Stab(X)|, con Stab calcolato sulle 8 immagini (se w<r solo
// gli elementi di Klein possono fissare X). Controllo interno: somma su rappresentanti
// di |O| = hollow (altrimenti "ERRORE" su stderr e codice d'uscita 3).
// Uscita: "hollow" identico, "pairs" = somma |O| c (confrontabile con i registri),
// "pairs_free" = somma di c sui rappresentanti (compagne per figura libera),
// "orbite" = numero di figure libere. L'esempio A,B e le righe su stderr riguardano
// solo i rappresentanti canonici (campo "orbita" = |O|).
// RIGHE_VERIFICA=1: ricostruisce TUTTE le foglie, verifica c(X)=c(canonico(X)) e anche
// l'invarianza del numero di soluzioni grezze di ricostruisci (comprese X, -X e figure con fori);
// stampa anche "pairs_orig" (conteggio di righe_par) e "discordanze".
// RIGHE_PARTE=i/k (0<=i<k): elabora solo i blocchi di 64 foglie con indice di blocco
// = i mod k (assegnazione deterministica e intercalata); aggiunge "parte" e "foglie".
// Sommando le k uscite si ottengono esattamente hollow, pairs, pairs_free, orbite
// (canonicita' e |O| dipendono solo dalla foglia). Il controllo somma|O|=hollow vale solo con k=1.
// Da righe_par.cpp, differenze rispetto a righe.cpp:
//  - K=32 righe (n<=31) e componenti di frontiera a 16 bit (larghezza w<=16);
//    B=53 resta: la decodifica y=(p+B/2)/B richiede |dx|<=w-1<=15<26.
//  - le foglie del DAG (figure candidate) sono numerate nell'ordine di righe.cpp
//    e distribuite a blocchi tramite un contatore atomico; i totali sono somme,
//    quindi indipendenti dal numero di thread. L'esempio "A","B" nel JSON e'
//    quello della foglia di indice minimo, come nel calcolo sequenziale.
//  - ogni coppia trovata e' stampata su stderr come riga JSON con entrambe le figure.
#include <algorithm>
#include <atomic>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <map>
#include <mutex>
#include <thread>
#include <tuple>
#include <vector>
using namespace std;
constexpr int K=32, B=53; // B>=2*16-1 e B/2>15: distanze B*dy+dx iniettive
constexpr int WMAX=16;
int N,H,w,T=1;
using Fig=vector<pair<int,int>>;

int rev16[1<<16];
bool verifica=false;
mutex muVer;
map<vector<int>,pair<long long,long long>> visti; // solo verifica: forma canonica -> (c, soluzioni grezze)
atomic<long long> discordanze{0};

struct Lavoro{
    int rows[K],posi[K],distanz[K*B],diam;
    long long grezzi=0;                    // tutte le soluzioni (anche con fori): solo per verifica
    long long foglie=0;                    // foglie elaborate (in questa parte)
    long long candidati=0,positivi=0;      // positivi = c della foglia corrente
    long long pairsRic=0,pairsFree=0,orbite=0,orbSomma=0,pairsOrig=0;
    int ordine=0;                          // |O| della foglia corrente
    int mn[K];
    // Restituisce |Stab(X)| e mette in mn la minima immagine con le stesse dimensioni.
    int stabilizzatore(int h){
        int img[K],st=0;
        copy(rows,rows+h,mn);
        int ng=(w==h)?8:4;                 // g&4: trasposizione (solo se quadrata)
        for(int g=0;g<ng;g++){
            for(int j=0;j<h;j++){
                int s=(g&2)?h-1-j:j,v;
                if(g&4){v=0;for(int i=0;i<h;i++)v|=((rows[i]>>s)&1)<<i;}
                else v=rows[s];
                if(g&1)v=rev16[v]>>(16-w);
                img[j]=v;
            }
            if(equal(img,img+h,rows))st++;
            if(lexicographical_compare(img,img+h,mn,mn+h))copy(img,img+h,mn);
        }
        return st;
    }
    unsigned long long foglia=0;          // indice della foglia in esame
    unsigned long long primo=~0ULL;       // foglia del primo esempio
    Fig A,C;
    vector<tuple<unsigned long long,Fig,Fig,int>> tutte; // (foglia, buca, compagna, |O|)
    Lavoro(){fill(begin(distanz),end(distanz),0);}

    int flood(int z[K+2][K+2],int a,int b,int tinta){
        if(a<0||b<0||a>=K+2||b>=K+2||z[a][b]!=tinta)return 0;
        z[a][b]=2;
        return 1+flood(z,a+1,b,tinta)+flood(z,a-1,b,tinta)
                +flood(z,a,b+1,tinta)+flood(z,a,b-1,tinta);
    }
    void esamina(int height,int minimo){
        int z[K+2][K+2]={};
        for(int i=0;i<N;i++){
            int y=(posi[i]+B/2)/B,x=posi[i]-B*y-minimo;
            assert(x>=0&&x<w&&y>=0&&y<height);
            z[x+1][y+1]=1;
        }
        for(int x=1;x<w;x++)for(int y=1;y<height;y++){
            if(z[x][y]==z[x+1][y+1] && z[x][y+1]==z[x+1][y] && z[x][y]!=z[x+1][y])return;
        }
        if(flood(z,1-minimo,1,1)!=N||flood(z,0,0,0)!=(K+2)*(K+2)-N)return;
        ++positivi;
        if(!ordine)return;                 // (solo verifica) foglia non canonica
        Fig a,c;
        for(int j=0;j<height;j++)for(int i=0;i<w;i++)if(rows[j]&(1<<i))a.emplace_back(i,j);
        for(int i=0;i<N;i++){
            int y=(posi[i]+B/2)/B;
            c.emplace_back(posi[i]-B*y-minimo,y);
        }
        if(foglia<primo){primo=foglia;A=a;C=c;}
        if(tutte.size()<100000)tutte.emplace_back(foglia,a,c,ordine);
    }
    void ricostruisci(int m,int l,int ultimo,int precedente,int minimo,int massimo,int height){
        if(m==N){++grezzi;esamina(height,minimo);return;}
        while(l>0&&!distanz[l])--l;
        assert(l>0);
        for(int p:{diam-l,l}){
            if(ultimo==l && p<=precedente)continue;
            int x=p-B*((p+B/2)/B);
            int a=min(minimo,x),b=max(massimo,x);
            if(b-a>=w)continue;
            int i=0;
            for(;i<m;i++){
                int d=abs(p-posi[i]);
                if(!distanz[d])break;
                --distanz[d];
            }
            if(i==m){
                posi[m]=p;
                ricostruisci(m+1,l,l,p,a,b,height);
            }
            while(i>0)++distanz[abs(p-posi[--i])];
            if(l==diam-l)break;
        }
    }
    void prova(int h){
        int peso=w==h?1:2;
        candidati+=peso;foglie++;
        int st=stabilizzatore(h);
        bool canonico=equal(mn,mn+h,rows);
        ordine=canonico?8/st:0;
        if(canonico){orbite++;orbSomma+=ordine;}
        if(!canonico&&!verifica)return;
        positivi=0;grezzi=0;
        int v[K]={},count=0;
        for(int j=0;j<h;j++)for(int a=rows[j];a;a&=a-1)v[count++]=B*j+__builtin_ctz(a);
        assert(count==N && count>=2 && count<K);
        assert(B*(h-1)+w<=K*B);
        for(int i=1;i<N;i++)for(int j=0;j<i;j++)++distanz[v[i]-v[j]];
        diam=v[count-1]-v[0];posi[0]=0;posi[1]=diam;--distanz[diam];
        int dx=diam-B*(h-1);
        ricostruisci(2,diam,-1,-1,min(dx,0),max(dx,0),h);
        ++distanz[diam];
        for(int i=1;i<N;i++)for(int j=0;j<i;j++)--distanz[v[i]-v[j]];
        if(canonico){pairsRic+=positivi*ordine;pairsFree+=positivi;}
        if(verifica){
            pairsOrig+=positivi*peso;
            vector<int> chiave(mn,mn+h);chiave.push_back(w);
            lock_guard<mutex> g(muVer);
            auto [it,nuovo]=visti.try_emplace(chiave,positivi,grezzi);
            if(!nuovo&&it->second!=make_pair(positivi,grezzi))++discordanze;
        }
    }
};

int unita(int a){return __builtin_popcount(unsigned(a));}
int tratti(int a){return unita(a&~(a<<1));}

// Una componente sulla frontiera e' una maschera di colonne, 16 bit per componente.
using Gruppi=unsigned __int128;
struct Stato{
    int restano,r,prev,estremi,chi,q;
    Gruppi g;
    auto chiave()const{return tie(restano,r,prev,estremi,chi,q,g);}
    bool operator<(Stato const&b)const{return chiave()<b.chiave();}
};
struct Nodo {bool finale=false;vector<Nodo*> prossime;int maschera;unsigned long long foglie=0;bool contato=false;};
map<Stato,Nodo> memo;
Gruppi avanti(Gruppi gruppi,int nuovo){
    int a[2*WMAX],n=0;
    while(gruppi){
        int k=int(gruppi&0xFFFF);
        if(!(k&nuovo))return 0; // componente che non potra' piu' riconnettersi
        a[n++]=k&nuovo;gruppi>>=16;
    }
    for(int v=nuovo;v;){
        int part=0;
        for(int b=v&-v;b&v;b<<=1)part|=b;
        v^=part;
        for(int i=0;i<n;){
            if(part&a[i]){part|=a[i];a[i]=a[--n];}
            else i++;
        }
        a[n++]=part;
    }
    assert(n<=8);
    Gruppi out=0;
    for(int i=0;i<n;i++)out=(out<<16)|Gruppi(a[i]);
    return out;
}
Nodo* crea(Stato s){
    auto [it,nuovo]=memo.try_emplace(s);
    Nodo &node=it->second;
    if(nuovo){
        node.maschera=s.prev;
        int bordi=(1<<(w-1))|1;
        if(s.restano==0){
            node.finale=(s.chi==1-H && s.estremi==bordi && s.r>=w && s.g<Gruppi(65536));
        }else if(s.r+s.restano>=w && s.r+w+s.q<N+1-3*H){
            for(int t=1;t<(1<<w);t++){
                int k=unita(t);
                if(k>s.restano||(s.prev&&!(t&s.prev)))continue;
                int a=t^s.prev;
                if((a&(a>>1)&(t^(t>>1)))!=0)continue;
                int q=s.q+unita((s.prev&t)&((s.prev&t)>>1));
                if(s.r+1+w+q>N+1-3*H)continue;
                Gruppi g=avanti(s.g,t);
                if(!g)continue;
                Stato z{s.restano-k,s.r+1,t,s.estremi|(bordi&t),s.chi+tratti(t)-tratti(t&s.prev),q,g};
                Nodo* child=crea(z);
                if(child)node.prossime.push_back(child);
            }
        }
    }
    return node.finale||!node.prossime.empty()?&node:nullptr;
}
unsigned long long conta(Nodo* z){
    if(z->contato)return z->foglie;
    unsigned long long c=z->finale?1:0;
    for(Nodo* v:z->prossime)c+=conta(v);
    z->contato=true;z->foglie=c;
    return c;
}

// Distribuzione dinamica a blocchi di foglie con contatore atomico.
constexpr unsigned long long BLOCCO=64;
// Solo per verifica: RIGHE_W=k limita alla larghezza k, RIGHE_FOGLIE=1 stampa le foglie su stderr.
bool stampaFoglie=false;
atomic<unsigned long long> prossimo;
unsigned long long totale;
// RIGHE_PARTE=i/k: solo i blocchi di BLOCCO foglie con indice di blocco = i (mod k).
unsigned long long parteI=0,parteK=1;
struct Giro{
    Lavoro& L; unsigned long long lo,hi; bool finito=false;
    void reclama(){
        unsigned long long c=prossimo.fetch_add(1);
        lo=(c*parteK+parteI)*BLOCCO;hi=lo+BLOCCO;
        if(lo>=totale)finito=true;
    }
    // Stesso ordine di visita di percorri() in righe.cpp; base = indice della prima foglia.
    void percorri(Nodo* z,int r,unsigned long long base){
        if(finito)return;
        while(!finito&&hi<=base)reclama();
        if(finito||lo>=base+z->foglie)return;
        if(z->finale){
            L.foglia=base;
            if(stampaFoglie){
                static mutex mu;lock_guard<mutex> g(mu);
                cerr<<"F "<<w<<" "<<r;for(int j=0;j<r;j++)cerr<<" "<<L.rows[j];cerr<<"\n";
            }
            L.prova(r);return;
        }
        for(Nodo* v:z->prossime){
            if(finito)return;
            if(lo<base+v->foglie){L.rows[r]=v->maschera;percorri(v,r+1,base);}
            base+=v->foglie;
        }
    }
};
void mostra(ostream& o,const Fig& s){
    o<<"[";
    for(unsigned i=0;i<s.size();i++)o<<(i?",":"")<<"["<<s[i].first<<","<<s[i].second<<"]";
    o<<"]";
}
int main(int argc,char**argv){
    if(argc!=4&&argc!=5)return 2;
    H=atoi(argv[1]);int lo=atoi(argv[2]),hi=atoi(argv[3]);
    if(argc==5)T=atoi(argv[4]);
    if(H<1||lo<1||hi<lo||hi>=K||T<1||(hi+1-3*H)/2>WMAX)return 2;
    int soloW=getenv("RIGHE_W")?atoi(getenv("RIGHE_W")):0;
    stampaFoglie=getenv("RIGHE_FOGLIE")!=nullptr;
    verifica=getenv("RIGHE_VERIFICA")!=nullptr;
    if(const char* pa=getenv("RIGHE_PARTE")){
        long long i=-1,k=0;
        if(sscanf(pa,"%lld/%lld",&i,&k)!=2||k<1||i<0||i>=k)return 2;
        parteI=i;parteK=k;
    }
    for(int x=0;x<(1<<16);x++){int y=0;for(int i=0;i<16;i++)if(x>>i&1)y|=1<<(15-i);rev16[x]=y;}
    static_assert(2*WMAX-1<=B && B/2>WMAX-1,"codifica distanze");
    for(N=lo;N<=hi;N++){
        long long candidati=0,pairsRic=0,pairsFree=0,orbite=0,orbSomma=0,pairsOrig=0,foglie=0;
        Fig A,C;bool trovato=false;
        vector<tuple<int,unsigned long long,Fig,Fig,int>> tutte;
        visti.clear();discordanze=0;
        for(w=3;2*w<=N+1-3*H;w++){
            if(soloW&&w!=soloW)continue;
            memo.clear();
            Nodo* radice=crea({N,0,0,0,0,0,0});
            if(!radice)continue;
            totale=conta(radice);
            prossimo=0;
            vector<Lavoro*> lav(T);
            vector<thread> th;
            for(int t=0;t<T;t++){
                lav[t]=new Lavoro();
                th.emplace_back([&,t]{
                    Giro g{*lav[t],0,0};
                    g.reclama();
                    g.percorri(radice,0,0);
                });
            }
            for(auto& x:th)x.join();
            unsigned long long primo=~0ULL;int chi=-1;
            for(int t=0;t<T;t++){
                candidati+=lav[t]->candidati;foglie+=lav[t]->foglie;pairsRic+=lav[t]->pairsRic;pairsFree+=lav[t]->pairsFree;
                orbite+=lav[t]->orbite;orbSomma+=lav[t]->orbSomma;pairsOrig+=lav[t]->pairsOrig;
                if(lav[t]->primo<primo){primo=lav[t]->primo;chi=t;}
                for(auto& e:lav[t]->tutte)tutte.emplace_back(w,get<0>(e),get<1>(e),get<2>(e),get<3>(e));
            }
            if(!trovato&&chi>=0){A=lav[chi]->A;C=lav[chi]->C;trovato=true;}
            for(auto p:lav)delete p;
        }
        memo.clear();
        cout<<"{\"n\":"<<N<<",\"h\":"<<H<<",\"hollow\":"<<candidati<<",\"pairs\":"<<pairsRic
            <<",\"pairs_free\":"<<pairsFree<<",\"orbite\":"<<orbite;
        if(parteK>1)cout<<",\"parte\":\""<<parteI<<"/"<<parteK<<"\",\"foglie\":"<<foglie;
        if(verifica)cout<<",\"pairs_orig\":"<<pairsOrig<<",\"discordanze\":"<<discordanze;
        if(trovato){cout<<",\"A\":";mostra(cout,C);cout<<",\"B\":";mostra(cout,A);}
        cout<<"}"<<endl;
        sort(tutte.begin(),tutte.end());
        for(auto& e:tutte){
            cerr<<"{\"n\":"<<N<<",\"h\":"<<H<<",\"w\":"<<get<0>(e)<<",\"foglia\":"<<get<1>(e)
                <<",\"buca\":";mostra(cerr,get<2>(e));cerr<<",\"compagna\":";mostra(cerr,get<3>(e));cerr<<",\"orbita\":"<<get<4>(e)<<"}\n";
        }
        cerr.flush();
        if((parteK==1&&orbSomma!=candidati)||(verifica&&(discordanze||pairsOrig!=pairsRic))){
            cerr<<"ERRORE n="<<N<<" somma|O|="<<orbSomma<<" hollow="<<candidati<<"\n";
            return 3;
        }
    }
}
