// Ganzzahliges Zertifikat für die Reduzierbarkeit im Kempe-Kegel.
//
// Geprüft wird je Konfiguration der Liste U'' (Format wie U_2822, Ringknoten
// zuerst): zu einem Paar (Ring, Zählvektor) wird ein y aus drei ganzen Zahlen
// je Ringtyp nachgewiesen mit nichtnegativen Bahnsummen und strikt negativer
// Typensumme auf den nicht fortsetzbaren Typen. Daraus folgt, dass kein von
// null verschiedenes Element des Kempe-Kegels auf den fortsetzbaren Typen
// verschwindet, also die Kegel-(B)-Reduzierbarkeit aus V4. Die mengenbasierte
// D-Reduzierbarkeit kann daraus nicht gefolgert werden, weil eine
// Kempe-konsistente Typenmenge kein Kegel-Element enthalten muss.
// Satz, Beweis und Gegenbeispiel: notes/v23.md.
//
// Der Quotiententest belegt zusätzlich die lokale Zählschranke aus Beweis.md,
// §11. Die Einzelknotenvermutung aus V22 bleibt davon unabhängig.
//
// Herkunft: der Rumpf stammt aus dem ersten Entwurf (`proof-orig.cpp`), dazu
// kommt der Block `audit` weiter unten, der die Bahnzerlegung des Kempe-Systems
// unabhängig nachrechnet (Catalan-Zahlen, Klammerwörter, Paritäten). Er wird
// beim ersten Aufbau eines Rings aufgerufen. Die Datei ist eingefroren; die
// Generatoren aus der Suchphase (`prepare.py`, `mkdual.py`, `repair.py`) sind
// nach `results/v23_work/alt/` verschoben und für das Ergebnis nicht nötig.
//
// Aufruf: zaehlen LISTE.conf AUFTRAEGE PREISE7 [AUSGABE_PREISE]
// Je Auftrag vier Felder: id schritte dämpfung reps. Ausgabe: zehn Felder.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <limits>
#include <map>
#include <sstream>
#if defined(__unix__) || defined(__APPLE__)
#include <sys/resource.h>
#endif
#include <numeric>
#include <stdexcept>
#include <tuple>
#include <utility>
#include <vector>
using namespace std;
using Z = int64_t;
constexpr int K = 15;
constexpr int N = 30;

void require(bool ok, const char* msg) {
    if (!ok) throw runtime_error(msg);
}

struct Patch {
    int id=0, n=0, k=0, expected=0;
    vector<int> adj[N];
    bool read(istream& in) {
        in >> ws;
        if (in.eof()) return false;
        int rest, contract;
        in >> id >> n >> k >> expected >> rest >> contract;
        require(in && 4<=k && k<=K && k<n && n<=N && rest==0 && contract==0, "Kopf");
        for (int i=0;i<n;i++) {
            int v, d;
            in >> v >> d;
            require(in && v==i+1 && d>=2 && d<n, "Knoten");
            adj[i].resize(d);
            for (int& j:adj[i]) {
                in >> j;
                require(in && j>0 && j<=n && j!=v, "Nachbar");
                --j;
            }
        }
        int ignore;
        for (int i=0;i<n;i++) in >> ignore;
        require(bool(in),"Koordinaten");
        return true;
    }
};

using Pairing=vector<pair<int,int>>;
vector<Pairing> matchings(int first, int end) {
    if (first==end) return {{}};
    vector<Pairing> out;
    // Der Partner von first trennt zwei gerade Teilintervalle.
    for (int j=first+1;j<end;j+=2)
        for (auto a:matchings(first+1,j))
            for (auto b:matchings(j+1,end)) {
                Pairing p{{first,j}};
                p.insert(p.end(),a.begin(),a.end());
                p.insert(p.end(),b.begin(),b.end());
                out.push_back(p);
            }
    return out;
}

// Für 2m freie Kanten bleibt nach der Wahl der ersten Farbe und
// der Paritätsbedingung ein Wort aus 2m-2 Bits. Für jede Paarung
// zerfallen diese Wörter in Bahnen von je 2^(m-1) Wörtern.
struct Orbits {
    int width=0;
    vector<uint16_t> flat;
    void init(int m) {
        width=1<<(m-1);
        const int size=width*width;
        auto all=matchings(0,2*m);
        for (auto &p:all) {
            vector<bool> used(size);
            const size_t before=flat.size();
            for (int x=0;x<size;x++) if (!used[x]) {
                vector<int> row{x};
                for (int j=1;j<m;j++) {
                    auto [a,b]=p[j];  // Paar mit der ersten Kante bleibt unverändert
                    int mask=((1<<(a-1)) | (1<<(b-1))) & (size-1);
                    int old=int(row.size());
                    for (int i=0;i<old;i++) row.push_back(row[i]^mask);
                }
                require(int(row.size())==width,"Bahnbreite");
                for (int y:row) {
                    require(!used[y],"doppelte Bahn");
                    used[y]=true;
                    flat.push_back(uint16_t(y));
                }
            }
            require(flat.size()==before+size,"fehlende Bahn");
        }
    }
};

struct Block {
    int m;
    vector<int> index;
};

struct Ring {
    int k;
    int types=0;
    vector<int> ids;
    vector<Block> blocks;
    Orbits system[K/2+1];

    // Die Kantendifferenzen 1,2,3 werden nach ihrem ersten
    // Vorkommen umbenannt. Nur Umbenennungen werden identifiziert.
    int trits(const int* word) const {
        int name[4]{-1,-1,-1,-1}, next=0, code=0;
        for(int i=0;i<k;i++) {
            int &v=name[word[i]];
            if (v<0) v=next++;
            code=3*code+v;
        }
        return code;
    }
    void enumerate(int pos,int high,int sum,int code) {
        if (pos==k) {
            if (sum==0) ids[code]=types++;
            return;
        }
        for(int c=1;c<=min(3,high+1);c++)
            enumerate(pos+1,max(high,c),sum^c,code*3+c-1);
    }
    explicit Ring(int r): k(r) {
        int p=1;
        for(int i=1;i<k;i++) p*=3;
        ids.assign(p,-1);
        enumerate(0,0,0,0);
        require(types==(3*p+(k%2 ? -3 : 15))/24,"Typenzahl");
        // Der konstante Typ liegt beim vollen Träger zweimal vor.
        vector<int> seen(types);
        for(int m=1;m<=k/2;m++) system[m].init(m);
        for(int s=1;s<(1<<k);s++) {
            int b=__builtin_popcount(s);
            if(b%2) continue;
            Block t{b/2,{}};
            int w[K],a[K],p0=0;
            for(int i=0;i<k;i++) {
                w[i]=3;
                if ((s>>i)&1) a[p0++]=i;
            }
            w[a[0]]=1;
            for(int x=0;x<(1<<(b-2));x++) {
                for(int j=1;j<b-1;j++) w[a[j]]=1+((x>>(j-1))&1);
                w[a[b-1]]=1+((k+__builtin_popcount(x))&1);
                int i=ids[trits(w)];
                require(i>=0,"Parität");
                t.index.push_back(i);
                seen[i]+=(b==k && x==0 ? 2:1);
            }
            blocks.push_back(std::move(t));
        }
        for(int i=0;i<types;i++) require(seen[i]==(i==0 && k%2==0 ? 2 : 3),"Trägerzahl");
    }

    // Alle direkten Fortsetzungen. Ein festes Dreieck hat die Farben
    // 0,1,2, damit jede Bahn unter den 24 Farbpermutationen einmal vorkommt.
    vector<int> extend(const Patch& c) const {
        vector<int> count(types);
        int color[N],order[N];
        fill(color,color+N,-1);
        order[0]=0; order[1]=1; order[2]=c.adj[0].at(1);
        for(int j=0;j<3;j++) for(int t=0;t<j;t++) {
            const auto& nb=c.adj[order[j]];
            require(find(nb.begin(),nb.end(),order[t])!=nb.end(),"Startdreieck");
        }
        for(int j=0;j<3;j++) color[order[j]]=j;
        vector<int> earlier[N];
        for(int j=3;j<c.n;j++) {
            int best=-1, score=-1;
            for(int u=0;u<c.n;u++) if (color[u]<0) {
                int v=(u>=k);
                for(int y:c.adj[u]) if(color[y]>=0) v+=2;
                if(v>score) {score=v;best=u;}
            }
            require(best>=0,"Reihenfolge");
            order[j]=best;
            for(int y:c.adj[best]) if(color[y]>=0) earlier[best].push_back(y);
            color[best]=0;
        }
        auto dfs = [&](auto&& self,int j)->void {
            if(j==c.n) {
                int w[K];
                for(int i=0;i<k;i++) w[i]=color[i]^color[(i+1)%k];
                int h=ids[trits(w)];
                require(h>=0,"Färbung");
                require(count[h]<1000000000,"Überlauf");
                ++count[h];
                return;
            }
            int u=order[j], avail=15;
            for(int y:earlier[u]) avail&=~(1<<color[y]);
            for(int z=avail;z;z&=z-1) {
                color[u]=__builtin_ctz(z);
                self(self,j+1);
            }
        };
        dfs(dfs,3);
        require(count_if(count.begin(),count.end(),[](int v){return v>0;})==c.expected,
                "Anzahl fortsetzbarer Typen");
        return count;
    }

};
// Unabhängige Strukturkontrollen. Klammerwörter statt Intervallrekursion,
// Paritäten an den Paaren statt Erzeugung durch Umschalten.
void audit(const Ring& r) {
    constexpr int catalan[] = {1,1,2,5,14,42,132,429};
    for(int m=1;m<=r.k/2;m++) {
        const auto& a=r.system[m];
        const int w=1<<(m-1), size=w*w;
        require(a.width==w && int(a.flat.size())==size*catalan[m],"Catalan");
        auto all=matchings(0,2*m);
        vector<int> actual, target;
        for(int mask=0;mask<(1<<(2*m));mask++) {
            int height=0;
            for(int i=0;i<2*m && height>=0;i++) height+=(mask>>i&1)?1:-1;
            if(height==0) target.push_back(mask);
        }
        require(int(all.size())==catalan[m],"Anzahl Paarungen");
        for(int j=0;j<catalan[m];j++) {
            const auto& matching=all[j];
            int mask=0;
            for(auto [u,v]:matching) {
                require(u>=0 && u<v && v<2*m,"Enden");
                mask|=1<<u;
            }
            vector<int> stack;
            for(int i=0;i<2*m;i++) {
                if(mask>>i&1) stack.push_back(i);
                else {
                    require(!stack.empty(),"Klammerfolge");
                    auto p=make_pair(stack.back(),i);
                    require(find(matching.begin(),matching.end(),p)!=matching.end(),"Kreuzung");
                    stack.pop_back();
                }
            }
            require(stack.empty() && int(matching.size())==m,"Klammern");
            actual.push_back(mask);
            vector<bool> seen(size);
            for(int i=0;i<size;i+=w) {
                int parity=-1;
                for(int l=0;l<w;l++) {
                    int h=a.flat[size*j+i+l];
                    require(h<size && !seen[h],"Bahnzerlegung");
                    seen[h]=true;
                    int bits=(h<<1)|(((r.k+__builtin_popcount(unsigned(h)))&1)<<(2*m-1));
                    int s=0;
                    for(auto [u,v]:matching) s=2*s+(((bits>>u)^(bits>>v))&1);
                    if(l==0) parity=s;
                    require(s==parity,"Paarparitäten");
                }
            }
        }
        sort(actual.begin(),actual.end());
        require(actual==target,"Liste der Paarungen");
    }
    // Für jeden Typ unabhängig die Masken der drei Träger bestimmen.
    // Zu jedem nichtleeren Träger gehört genau ein kanonisches Bitwort.
    vector<array<int,3>> masks(r.types);
    int num=0;
    for(int i=0;i<int(r.ids.size());i++) if(r.ids[i]>=0) {
        require(r.ids[i]==num,"Nummerierung");
        auto& a=masks[num++];
        int val=i, total=0;
        for(int h=r.k-1;h>=0;h--) {
            int digit=val%3;
            val/=3;
            total^=digit+1;
            for(int p=0;p<3;p++) if(digit!=p) a[p]|=1<<h;
        }
        sort(a.begin(),a.end());
        require(total==0,"Wortsumme");
    }
    require(num==r.types,"Typenindex");
    vector<int> seen(num);
    int last=0;
    for(auto& b:r.blocks) {
        require(!b.index.empty() && b.index.size()<=4096,"Blockgrösse");
        int a=b.index[0];
        int s=masks[a].at((!a && r.k%2==0)?1:seen[a]);
        require(s>last && __builtin_popcount(unsigned(s))==2*b.m,"Trägerfolge");
        last=s;
        int word=0;
        for(int t:b.index) {
            int j=(!t && r.k%2==0)?1:seen[t];
            require(masks[t].at(j)==s,"Träger zu Typ");
            int other=masks[t][(j+1)%3], x=0, h=0, first=-1;
            for(int v=0;v<r.k;v++) if(s>>v&1) {
                int bit=other>>v&1;
                if(first<0) first=bit;
                x|=(first^bit)<<h++;
            }
            require(((x>>1)&((1<<(h-2))-1))==word++,"Stelle im Block");
            seen[t]++;
        }
    }
    require(int(r.blocks.size())==(1<<(r.k-1))-1,"Blockzahl");
    for(int i=0;i<num;i++) require(seen[i]==(i==0 && r.k%2==0 ? 1:3),"Typ fehlt");
}

// Die Suche produziert drei ganze Zahlen je Randtyp. Nur die anschliessende
// direkte Kontrolle (verify) ist für den Beweis erheblich.
constexpr int unit=1<<14;

struct System {
    const Ring& r;
    const vector<int>& count;
    struct G {
        vector<int> slot;
        vector<uint16_t> pure;   // Bahnen ohne fortsetzbaren Typ
        int m;
    };
    vector<G> groups;
    vector<Z> x,last;
    bool even;
    bool full=false;
    System(const Ring& rt,const vector<int>& cnt):r(rt),count(cnt),even(r.k%2==0) {
        x.resize(3*r.types);
        for(int i=0;i<r.types;i++) if(!count[i])
            for(int j=0;j<3;j++) x[3*i+j]=-unit;
        // Das konstante Wort hat einen leeren und zwei volle Träger.
        if(even) {x[0]=x[1]=count[0]?0:-(unit*3)/2; x[2]=0;}
        last=x;
        vector<int> deg(r.types);
        groups.reserve(r.blocks.size());
        for(auto& b:r.blocks) {
            groups.emplace_back();
            G& g=groups.back();
            g.m=b.m;
            int n=int(b.index.size()),w=1<<(g.m-1);
            g.slot.reserve(n);
            bool good[4096];
            for(int j=0;j<n;j++) {
                int i=b.index[j];
                g.slot.push_back(3*i+deg[i]++);
                good[j]=count[i]>0;
            }
            auto& a=r.system[g.m].flat;
            for(size_t j=0;j<a.size();j+=w) {
                int t=0;
                while(t<w && !good[a[j+t]]) t++;
                if(t==w) g.pure.insert(g.pure.end(),a.begin()+j,a.begin()+j+w);
            }
        }
        for(int i=0;i<r.types;i++) require(deg[i]==(even && i==0 ? 1 : 3),"Vielfachheit");
    }

    // Eine negative Bahnsumme ausgleichen, dabei für jeden Typ die
    // Summe der drei Preise unverändert lassen. Der konstante Typ ist fix.
    template<int W>
    void project(const G& g) {
        const auto& rows=full ? r.system[g.m].flat : g.pure;
        if(rows.empty()) return;
        const int n=int(g.slot.size());
        Z v[4096];
        for(int i=0;i<n;i++) v[i]=x[g.slot[i]];
        const bool fixed=even && g.m*2==r.k;
        for(size_t j=0;j<rows.size();j+=W) {
            const uint16_t* a=rows.data()+j;
            Z sum=0;
            for(int i=0;i<W;i++) sum+=v[a[i]];
            if(sum<0) {
                Z d=(-sum+2*W-1)/(2*W);
                for(int i=0;i<W;i++) v[a[i]]+=2*d;
                if(fixed && a[0]==0) v[0]-=2*d;
            }
        }
        for(int i=0;i<n;i++) {
            int p=g.slot[i];
            if(v[i]==x[p]) continue;
            int t=p-p%3;
            Z d=(v[i]-x[p])/2;
            x[t]-=d;x[t+1]-=d;x[t+2]-=d;x[p]+=3*d;
            require(!fixed || i!=0,"konstanter Typ");
        }
    }
    void step(int damping) {
        for(size_t j=0;j<x.size();j+=3) {
            Z d0=x[j]-last[j], d1=x[j+1]-last[j+1];
            if(damping>0) { d0-=d0/damping; d1-=d1/damping; }
            for(int q=0;q<3;q++) last[j+q]=x[j+q];
            x[j]+=d0; x[j+1]+=d1; x[j+2]-=d0+d1;
        }
        for(auto& g:groups) switch(g.m) {
            case 1:project<1>(g);break;
            case 2:project<2>(g);break;
            case 3:project<4>(g);break;
            case 4:project<8>(g);break;
            case 5:project<16>(g);break;
            case 6:project<32>(g);break;
            case 7:project<64>(g);break;
            default:throw logic_error("m");
        }
    }

    Z loss() const {
        Z high=0;
        for(auto& g:groups) {
            const auto& rows=full ? r.system[g.m].flat : g.pure;
            Z v[4096];int w=1<<(g.m-1);
            int n=int(g.slot.size());
            for(int i=0;i<n;i++) v[i]=x[g.slot[i]];
            for(size_t j=0;j<rows.size();j+=w) {
                const uint16_t* a=rows.data()+j;
                Z sum=0;
                for(int i=0;i<w;i++) sum+=v[a[i]];
                high=max(high,(-sum+w-1)/w);
            }
        }
        return high;
    }

    // Gemeinsamer Zuschlag für die nicht fortsetzbaren Typen.
    // Die übrigen übernehmen in jeder Bahn deren Fehlbetrag zu gleichen
    // Teilen. Das Maximum der verlangten Anteile genügt in allen Bahnen.
    vector<Z> prices(Z eps) const {
        auto y=x;
        for(int i=0;i<r.types;i++) if(!count[i])
            for(int a=0;a<3;a++) y[i*3+a]+=eps;
        for(auto& g:groups) {
            int n=int(g.slot.size()),w=1<<(g.m-1);
            const auto& all=r.system[g.m].flat;
            Z v[4096],need[4096];
            for(int i=0;i<n;i++) {
                v[i]=count[g.slot[i]/3] ? 0 : y[g.slot[i]];
                need[i]=0;
            }
            for(size_t j=0;j<all.size();j+=w) {
                const uint16_t* a=all.data()+j;
                Z sum=0;
                for(int i=0;i<w;i++) sum+=v[a[i]];
                if(sum<0){
                    int c=0;
                    for(int i=0;i<w;i++) c+=count[g.slot[a[i]]/3]>0;
                    require(c>0,"nicht ausgeglichene Bahn");
                    Z pay=(-sum+c-1)/c;
                    for(int i=0;i<w;i++) need[a[i]]=max(need[a[i]],pay);
                }
            }
            for(int i=0;i<n;i++) if(count[g.slot[i]/3]) y[g.slot[i]]=need[i];
        }
        if(even && count[0]) y[1]=y[0];
        return y;
    }

    // Optionale zweite Phase, in der auch fortsetzbare Typen
    // eine feste Obergrenze erhalten. Nur für Nr. 797 erforderlich.
    vector<Z> balance(const vector<Z>& y,Z debt,int rounds) {
        x=y;
        const Z target=(Z(1)<<(r.k-1))-1;
        require(debt<=3*unit,"Fehlbetrag");
        const Z budget=((target-1)*debt*17/120)*6;
        for(int i=0;i<r.types;i++) if(count[i]) {
            Z* a=&x[3*i];
            Z s=a[0]+a[1]+a[2];
            if(even && i==0) {a[0]=a[1]=budget/2;a[2]=0;}
            else if(s<=budget) {
                Z add=(budget-s)/3;
                a[0]+=add;a[1]+=add;a[2]+=budget-s-2*add;
            } else {
                require(s<(Z(1)<<31) && budget<(Z(1)<<31),"Skalierung");
                a[0]=a[0]*budget/s;
                a[1]=a[1]*budget/s;
                a[2]=budget-a[0]-a[1];
            }
        }
        last=x;
        full=true;
        for(int j=0;j<rounds;j++) step(0);
        Z eps=loss();
        for(Z& v:x) v+=eps;
        return x;
    }
};

// Prüfkern. Keine Annahmen über Suchschritte, Rundung oder Konvergenz.
// Der Betrag jedes Preises ist kleiner als 2^47. Bahnen haben höchstens
// 64 Glieder, also passen Summen mit Reserve in vorzeichenbehaftete 64 Bit.
struct Result {
    Z debt=INT64_MAX, gain=0, orbits=0;
};
Result verify(const Ring& r,const vector<int>& count,const vector<Z>& y) {
    Result result;
    require(y.size()==3*count.size() && int(count.size())==r.types,"Geldwerte");
    for(Z q:y) require(-(Z(1)<<47)<q && q<(Z(1)<<47),"zu grosser Preis");
    for(int i=0;i<r.types;i++) {
        Z s=y[3*i]+y[3*i+1]+y[3*i+2];
        if(!count[i]) result.debt=min(result.debt,-s);
        else result.gain=max(result.gain,s);
    }
    require(result.debt>0 && result.debt<INT64_MAX,"kein positiver Betrag");
    vector<int> seen(r.types);
    if(r.k%2==0) require(y[0]==y[1] && y[2]>=0,"konstantes Wort");
    for(auto& b:r.blocks) {
        Z u[4096];
        const auto& sys=r.system[b.m];
        int w=sys.width;
        for(size_t j=0;j<b.index.size();j++){
            int i=b.index[j];
            require(seen[i]<3,"zu viele Träger");
            u[j]=y[3*i+seen[i]++];
        }
        for(size_t j=0;j<sys.flat.size();j+=w) {
            Z s=0;
            for(int q=0;q<w;q++) s+=u[sys.flat[j+q]];
            require(s>=0,"negative Bahnsumme");
            result.orbits++;
        }
    }
    for(int i=0;i<r.types;i++) require(seen[i]==(r.k%2==0 && i==0?1:3),"fehlender Träger");
    return result;
}


// Die Auftragsdatei gibt nur ID und die drei Suchparameter vor.
// Alle gemeldeten Werte werden aus der Zeichnung und den Preisen berechnet.
int run(int argc,char** argv) {
    if(argc!=4 && argc!=5) {
        cerr<<"zaehlen LISTE.conf AUFTRAEGE PREISE7 [AUSGABE_PREISE]\n";
        return 2;
    }
    ifstream file(argv[1]), jobs(argv[2]);
    require(file && jobs,"Eingabe");
    ofstream export_prices;
    if(argc==5) {
        export_prices.open(argv[4]);
        require(bool(export_prices),"Preisdatei");
    }
    map<int,tuple<int,int,int>> todo;
    int id,steps,damping,extra;
    while(jobs>>id) {
        jobs>>steps>>damping>>extra;
        require(jobs && steps>=0 && steps<=10000 && damping>=0 &&
                extra>=0 && extra<=10000,"Parameter");
        require(todo.emplace(id,make_tuple(steps,damping,extra)).second,"Doppelter Auftrag");
    }
    require(jobs.eof() && !todo.empty(),"keine Aufträge");
    Patch c;
    map<int,Ring> rings;
    while(c.read(file)) {
        auto it=todo.find(c.id);
        if(it==todo.end()) continue;
#if defined(__unix__) || defined(__APPLE__)
        struct rusage usage{};
        require(getrusage(RUSAGE_SELF,&usage)==0,"Speichermessung");
#ifdef __APPLE__
        constexpr long limit=1536L*1024*1024;
#else
        constexpr long limit=1536L*1024;
#endif
        require(usage.ru_maxrss<limit,"Speichergrenze");
#endif
        auto [n,d,reps]=it->second;
        todo.erase(it);
        auto [at,inserted]=rings.try_emplace(c.k,c.k);
        auto& r=at->second;
        if(inserted) audit(r);
        auto counts=r.extend(c);
        vector<Z> y;
        if(c.id==7) {
            require(!n && !d && !reps && c.k==8,"Nr. 7");
            ifstream explicit_prices(argv[3]);
            y.resize(3*r.types);
            for(Z& z:y) require(bool(explicit_prices>>z),"expliziter Preis");
            explicit_prices>>ws;
            require(explicit_prices.eof(),"überschüssige Preise");
        } else {
            require(n>0,"fehlende Suchschritte");
            System z(r,counts);
            for(int j=0;j<n;j++) z.step(d);
            Z eps=z.loss();
            require(eps<unit,"keine Gewichte");
            y=z.prices(eps);
            if(reps) {
                Result first=verify(r,counts,y);
                y=z.balance(y,first.debt,reps);
            }
        }
        Result s=verify(r,counts,y);
        Z Q=(Z(1)<<(r.k-1))-1;
        require(s.gain<=(Q-1)*s.debt,"Quotient");
        if(argc==5) {
            export_prices<<c.id<<" "<<r.types<<"\n";
            for(int i=0;i<r.types;i++)
                export_prices<<y[3*i]<<" "<<y[3*i+1]<<" "<<y[3*i+2]<<"\n";
            require(bool(export_prices),"Ausgabe");
        }
        cout<<c.id<<" "<<c.k<<" "<<n<<" "<<d<<" "<<reps<<" "<<s.debt<<" "<<s.gain<<" "
            <<s.orbits<<" "<<c.expected<<" "<<accumulate(counts.begin(),counts.end(),0LL)<<endl;
    }
    require(todo.empty(),"unbekannte Konfiguration");
    return 0;
}
int main(int argc,char** argv) {
    try {return run(argc,argv);}
    catch(const exception& e) {cerr<<"Prüffehler: "<<e.what()<<endl;return 1;}
}
