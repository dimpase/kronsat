// Direct verification in S_72. Requires C++17 and GMP.
// g++ -O3 -std=c++17 -fopenmp check_S72.cpp -lgmpxx -lgmp -o check_S72
// OMP_NUM_THREADS=6 ./check_S72
// Omit -fopenmp to run serially. All character values and sums use GMP.
//
// This calculation is independent of the binary-array certificate.
// For each cycle type rho, x and y are the two irreducible character
// values. With w = (72! / z_rho) x y, accumulate three types of sums.
//   w * Young permutation character -> monomial coefficient times 72!
//   w * irreducible character       -> Kronecker coefficient times 72!
//   w * product of power sums at (1,t,t^3,t^4) -> a univariate check.
// For the last sum we retain every power through t^66, enough to test
// that the four proposed supported monomials exhaust the exposed face.
#include <gmpxx.h>
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <deque>
#include <unordered_map>

using Z = mpz_class;
using Mask = std::uint64_t;
using Parts = std::array<int,6>;
using Content = std::array<int,4>;
constexpr int n = 72;
constexpr int k = 5;
constexpr int cutoff = 66;
using Poly = std::array<Z,cutoff+1>;
const Parts lambda = {17,15,13,11,9,7};
const Parts mu_transpose = {19,15,13,11,9,5};
const std::array<Content,k> targets = {{
  {32,29,7,4}, {34,25,11,2}, {33,27,9,3}, {34,26,8,4}, {32,28,10,2}
}};

void require(bool cond, const char *msg) {
    if (!cond) throw std::runtime_error(msg);
}

// A partition is represented by the set of its six beta numbers.
// Shorter partitions are padded by 0. A bit at position b means b is present.
Mask beta(Parts p) {
    int sum = 0;
    Mask x = 0;
    for (int i = 0; i < 6; ++i) {
        require(p[i]>=0 && (!i || p[i-1]>=p[i]), "bad shape");
        int b = p[i]+5-i;
        require(b<64, "beta number too large");
        x |= Mask(1)<<b;
        sum += p[i];
    }
    require(sum==n, "wrong degree");
    return x;
}

Z factorial(int m) {
    Z result;
    mpz_fac_ui(result.get_mpz_t(), m);
    return result;
}

Z dimension(const Parts &p) {
    // Hook-length formula, used only to check the identity class.
    Z hooks=1;
    for(int i=0;i<6;++i) for(int j=1;j<=p[i];++j) {
        int h=p[i]-j+1;
        for(int t=i+1;t<6;++t) h += (p[t]>=j);
        hooks *= h;
    }
    return factorial(n)/hooks;
}

// A node represents a cycle type obtained by adding its largest cycle
// to the parent's cycle type. All descendants share this same smaller type.
// Discard both character caches on returning from this subtree.
struct Node {
    Node *parent;
    int r;
    std::unordered_map<Mask,Z> ir_cache;
    std::unordered_map<unsigned,Z> perm_cache;
    Node(Node *p, int length):parent(p),r(length) {}

    Z irreducible(Mask m, bool save=true) {
        if (!parent) {
            require(m==63, "bad empty partition");
            return 1;
        }
        if (r>=64 || (m>>r)==0) return 0;
        if(save) {
            auto it=ir_cache.find(m);
            if(it!=ir_cache.end()) return it->second;
        }
        // Murnaghan-Nakayama. Move a bead r steps to a vacant position.
        // The height of the border strip counts the beads crossed.
        Z sum=0;
        Mask dest=(m>>r) & ~m;
        while(dest) {
            Mask lo=dest & -dest, hi=lo<<r;
            dest-=lo;
            Z term=parent->irreducible(m ^ lo ^ hi);
            if(__builtin_parityll(m & (hi-lo))) sum-=term;
            else sum+=term;
        }
        if(save) ir_cache.emplace(m,sum);
        return sum;
    }

    Z young(Content c, bool save=true) {
        // A fixed ordered decomposition into four blocks puts each cycle
        // wholly into one block. Count all choices even for equal sizes.
        if(!parent) {
            require(c==Content{}, "bad empty content");
            return 1;
        }
        if (r>c[0]) return 0;
        unsigned id=(((c[0]*73u+c[1])*73u+c[2])*73u+c[3]);
        if(save) {
            auto it=perm_cache.find(id);
            if(it!=perm_cache.end()) return it->second;
        }
        Z sum=0;
        for(int i=0; i<4 && c[i]>=r; ++i) {
            Content d=c;
            d[i]-=r;
            // Sorting the residual sizes reuses equal subproblems.
            for(int j=i; j<3 && d[j]<d[j+1]; ++j) std::swap(d[j],d[j+1]);
            sum+=parent->young(d);
        }
        if(save) perm_cache.emplace(id,sum);
        return sum;
    }
};

struct Check {
    const Z order=factorial(n);
    const Mask a=beta(lambda), b=beta(mu_transpose);
    Mask shapes[k];
    long classes=0, common=0, nonzero_a=0, nonzero_b=0;
    Z count=0, norm_a=0, norm_b=0, inner=0;
    Z mon[k], kron[k], plus[k], minus[k];
    long hits[k]{};
    Poly total;
    // The polynomial at depth h is the product for the h cycles
    // on the current path. Siblings reuse the same storage.
    Poly poly[n+1];
    void extend(int h, int r) {
        // 1 + t^r + t^(3r) + t^(4r) = (1 + t^r)(1 + t^(3r)).
        for (int j=0;j<=cutoff;++j) {
            poly[h][j]=poly[h-1][j];
            if(j>=r) poly[h][j]+=poly[h-1][j-r];
        }
        for(int j=cutoff;j>=3*r;--j) poly[h][j]+=poly[h][j-3*r];
    }
    Check() {
        poly[0][0]=1;
        for(int i=0;i<k;++i) {
            auto c=targets[i];
            shapes[i]=beta({c[0],c[1],c[2],c[3],0,0});
        }
    }

    void visit(Node &node, int len, const Z &centralizer) {
        ++classes;
        Z size;
        mpz_divexact(size.get_mpz_t(),order.get_mpz_t(),centralizer.get_mpz_t());
        count+=size;
        Z x=node.irreducible(a,false);
        Z y=node.irreducible(b,false);
        if((n-len)%2) y=-y;  // transpose mu via the sign character
        if (len==n) {
            require(x==dimension(lambda) && y==dimension(mu_transpose),"dimension check failed");
            std::cout << "Dimensions: " << x << "  " << y << std::endl;
        }
        if (x!=0) { ++nonzero_a; norm_a+=size*x*x; }
        if (y!=0) { ++nonzero_b; norm_b+=size*y*y; }
        if (x==0 || y==0) return;
        ++common;
        Z w=size*x*y;
        inner+=w;
        for (int j=0;j<=cutoff;++j)
            mpz_addmul(total[j].get_mpz_t(),w.get_mpz_t(),poly[len][j].get_mpz_t());
        for(int i=0;i<k;++i) {
            Z term=w*node.young(targets[i],false);
            mon[i]+=term;
            hits[i]+=(term!=0);
            if (term>0) plus[i]+=term;
            else minus[i]-=term;
            kron[i]+=w*node.irreducible(shapes[i],false);
        }
    }

    // Enumerate the partitions of 72 in ascending part order.
    // Adding the m-th cycle of length r multiplies z_rho by r*m.
    void walk(Node &node,int left,int len,int multiplicity,const Z &z) {
        if(left==0) {visit(node,len,z);return;}
        for(int r=std::max(3,node.r);r<=left;++r) {
            if(2*r>left) r=left; // only one part can remain
            int mult=r==node.r ? multiplicity+1 : 1;
            Node child(&node,r);
            extend(len+1,r);
            Z zz=z*(r*mult);
            walk(child,left-r,len+1,mult,zz);
        }
    }

    // Fix the numbers of 1- and 2-cycles. This splits the search
    // into independent tasks. All remaining cycles have length >= 3.
    void task(int ones,int twos) {
        std::deque<Node> path;
        path.emplace_back(nullptr,0);
        for(int i=1;i<=ones+twos;++i) {
            int r=(i<=ones ? 1 : 2);
            path.emplace_back(&path.back(),r);
            extend(i,r);
        }
        Z z=(factorial(ones)*factorial(twos))<<twos;
        walk(path.back(),n-ones-2*twos,ones+twos,0,z);
    }

    void merge(const Check &other) {
        classes+=other.classes; common+=other.common;
        nonzero_a+=other.nonzero_a; nonzero_b+=other.nonzero_b;
        count+=other.count; norm_a+=other.norm_a; norm_b+=other.norm_b;
        inner+=other.inner;
        for(int i=0;i<k;++i) {
            mon[i]+=other.mon[i]; kron[i]+=other.kron[i];
            plus[i]+=other.plus[i]; minus[i]+=other.minus[i]; hits[i]+=other.hits[i];
        }
        for(int j=0;j<=cutoff;++j) total[j]+=other.total[j];
    }

    void report() const {
        std::cout << "Classes: " << classes << "\nNonzero on lambda, mu, both: "
                  << nonzero_a << " " << nonzero_b << " " << common << "\n";
        require(classes==5392783 && count==order,"class enumeration failed");
        require(norm_a==order && norm_b==order && inner==0,"row orthogonality failed");
        std::cout << "Class mass = 72!, both norms = 1, inner product = 0\n";
        for(int i=0;i<k;++i) {
            require(mon[i]%order==0 && kron[i]%order==0,"nonintegral coefficient");
            auto t=targets[i];
            std::cout << "(" << t[0] << "," << t[1] << "," << t[2] << "," << t[3]
                      << ")  monomial = " << mon[i]/order << "  Kronecker = "
                      << kron[i]/order << "  nonzero monomial summands = " << hits[i]
                      << "\n  positive mass = " << plus[i]
                      << "\n  negative mass = " << minus[i] << "\n";
        }
        for(int j=0;j<=cutoff;++j) {
            require(total[j]%order==0,"nonintegral specialization");
            if(total[j]!=0)
                std::cout << "Specialization coefficient at t^" << j << " = " << total[j]/order << "\n";
            require(total[j]==(j==cutoff?4:0)*order,"unexpected specialization");
        }
        for(int i=0;i<k;++i)
            require(mon[i]==(i==2?0:1)*order && kron[i]==mon[i],"unexpected target");
        std::cout << "Verified f(1,t,t^3,t^4) = 4 t^66 + O(t^67).\n";
    }
};

int main() {
    Check result;
    #pragma omp parallel
    {
        Check local;
        #pragma omp for schedule(dynamic,1)
        for(int index=0;index<(n+1)*(n/2+1);++index) {
            int ones=index%(n+1), twos=index/(n+1);
            if(ones+2*twos<=n) local.task(ones,twos);
        }
        #pragma omp critical
        result.merge(local);
    }
    result.report();
}
