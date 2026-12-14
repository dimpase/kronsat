# An exact S_72 character check. No binary arrays, exposing weights or
# external libraries are inputs. All arithmetic is in GAP.
#
# One process:  gap -q -A -T -x 2048 check_S72.g < /dev/null
# Six processes:  gap -q -A -T -x 2048 run-hap.g < /dev/null
# The parallel launcher sets S72Worker before reading this file.
#
# A job fixes the counts of 1- and 2-cycles. The recursion then appends
# lengths in nondecreasing order. This shares character subproblems across
# all the cycle types of a job. Positions 1..7 of top hold the irreducible
# characters for lambda, mu' and the five targets. Positions 8..12 hold
# the corresponding Young permutation characters of the five targets.

Check72 := function(assigned)
  local n, a, b, targets, fact, choose, cache, ones, node, grow, value,
    gen, stamp, maxpart, top, stats, kron, plus, minus, hits, mu,
    scalar, visit, descend, T, pr, job, i, left, z, p1, p2, timer;
  n := 72;
  a := [17,15,13,11,9,7];
  b := [19,15,13,11,9,5]; # conjugate of mu
  targets := [[32,29,7,4],[34,25,11,2],[33,27,9,3],[34,26,8,4],[32,28,10,2]];
  mu := List([1..b[1]], j->Number(b, i->i>=j));
  fact := List([0..n], Factorial);
  ones := List([0..n], i -> ListWithIdenticalEntries(i,1));
  choose := List([1..6], i -> List([0..39], j -> Binomial(j,i)));
  cache := [[],[],[]];
  # kind 1: 6-row characters; 2: 4-row characters; 3: Young permutation characters.
  # The index of a subset b_1 < ... < b_d is 1 + sum_i binom(b_i,i).
  # A node records [size+1, last suffix ID, value, kind, parameters,
  # transitions by cycle length, optional cached value on (2,1,...,1)].
  # For irreducibles the parameters are beta numbers, for permutation
  # characters they are the remaining ordered block sizes, kept sorted.
  node := function(kind,size,par)
    local index, i, tab, beta;
    if kind = 3 then beta := BetaSet(par); else beta := par; fi;
    index := 1;
    for i in [1..Length(beta)] do
      index := index + choose[i][beta[i]+1];
    od;
    tab := cache[kind];
    if not IsBound(tab[index]) then
      tab[index] := [size+1,-1,0,kind,par,[]];
    fi;
    return tab[index];
  end;
  grow := function(v,k)
    local m, s, kind, par, pos, neg, i, j, b, c, perm;
    kind:=v[4]; par:=v[5]; m:=v[1]-1;
    pos:=[]; neg:=[];
    if k=1 then
      if kind=3 then
        s:=fact[m+1]/Product(par,x->fact[x+1]);
      else
        s:=CharValueSymmetric(m,par,ones[m+1]);
      fi;
      v[6][1]:=s;
      return;
    elif kind=3 then
      # Assign the current cycle to one labelled block in its entirety.
      # Equal sizes give repeated children and must retain their multiplicity.
      for i in [1..4] do
        if par[i]<k then break; fi;
        b:=ShallowCopy(par); b[i]:=b[i]-k; Sort(b);
        Add(pos,node(3,m-k,Reversed(b)));
      od;
    else
      # Cache the one-step Murnaghan--Nakayama rule. Moving a beta
      # number down by k removes a k-hook. Sorting gives its sign.
      for i in [1..Length(par)] do
        j:=par[i]-k;
        if j>=0 and not j in par then
          b:=ShallowCopy(par); b[i]:=j; perm:=SortingPerm(b);
          c:=node(kind,m-k,Permuted(b,perm));
          if SignPerm(perm)=1 then Add(pos,c); else Add(neg,c); fi;
        fi;
      od;
    fi;
    v[6][k]:=[pos,neg];
  end;
  top:=Concatenation([node(1,n,BetaSet(a)),node(1,n,BetaSet(b))],
      List(targets,t->node(2,n,BetaSet(t))),List(targets,t->node(3,n,t)));
  # Active suffixes of the descending cycle type have different sizes.
  # gen[m+1] identifies the current suffix of size m. When the enumeration
  # moves on, a different generation invalidates the obsolete value.
  gen := [0]; maxpart:=[0]; stamp:=0;
  value := function(v)
    local m, r, ch, h, result, key;
    m:=v[1]; if m=1 then return 1; fi;
    key:=gen[m];
    if v[2]=key then return v[3]; fi;
    r:=maxpart[m];
    # Use GAP directly on the transposition class as well as at identity.
    if r=2 and v[4]<>3 and (m=3 or maxpart[m-2]=1) then
      if not IsBound(v[7]) then
        v[7]:=CharValueSymmetric(m-1,v[5],Concatenation([2],ones[m-2]));
      fi;
      return v[7];
    fi;
    if not IsBound(v[6][r]) then grow(v,r); fi;
    ch:=v[6][r];
    if r=1 then return ch; fi;
    result:=0;
    for h in ch[1] do result:=result+value(h); od;
    for h in ch[2] do result:=result-value(h); od;
    v[2]:=key; v[3]:=result;
    return result;
  end;
  # Class count, class mass, nonzero counts for the two rows and
  # their intersection, two squared norms and the inner product.
  stats:=[0,0,0,0,0,0,0,0];
  kron:=[0,0,0,0,0]; plus:=ShallowCopy(kron);
  minus:=ShallowCopy(kron); hits:=ShallowCopy(kron); scalar:=0;
  T:=2^145;
  pr:=List([1..n],r->(1+T^r)*(1+T^(3*r)));
  visit := function(len,cen,pol,r)
    local class,x,y,weight,i,s,rho;
    class:=fact[73]/cen; stats[1]:=stats[1]+1; stats[2]:=stats[2]+class;
    # Both character values vanish for r>24. Their largest hooks
    # have lengths 22 and 24 respectively.
    if r>24 then return; fi;
    x:=value(top[1]); y:=value(top[2]);
    if len mod 2=1 then y:=-y; fi; # sign of the permutation, n even
    # Independently compare the cached values against the stock GAP formula
    # on every retained cycle type with at most two cycles of length >1.
    # In particular evaluate mu itself to check the sign convention.
    if len-p1<=2 then
      rho:=ShallowCopy(ones[p1+1]);
      if len-p1=2 then Add(rho,n-p1-r,1); fi;
      if len>p1 then Add(rho,r,1); fi;
      if x<>CharValueSymmetric(n,BetaSet(a),rho) or
         y<>CharValueSymmetric(n,BetaSet(mu),rho) then
        Error("GAP character comparison failed for ",rho);
      fi;
      for i in [1..5] do
        if value(top[2+i])<>CharValueSymmetric(n,BetaSet(targets[i]),rho) then
          Error("GAP target character comparison failed for ",rho);
        fi;
      od;
    fi;
    if x<>0 then stats[3]:=stats[3]+1; stats[6]:=stats[6]+class*x*x; fi;
    if y<>0 then stats[4]:=stats[4]+1; stats[7]:=stats[7]+class*y*y; fi;
    if x=0 or y=0 then return; fi;
    stats[5]:=stats[5]+1;
    weight:=class*x*y; stats[8]:=stats[8]+weight;
    for i in [1..5] do
      kron[i]:=kron[i]+weight*value(top[2+i]);
      s:=weight*value(top[7+i]);
      if s<>0 then
        hits[i]:=hits[i]+1;
        if s>0 then plus[i]:=plus[i]+s; else minus[i]:=minus[i]-s; fi;
      fi;
    od;
    scalar:=scalar+weight*pol*pr[r];
  end;
  # On adding the kth cycle of length r, z_rho is multiplied by r*k.
  # The last cycle fills the remainder. A nonfinal one uses at most half.
  descend := function(m,last,mult,len,cen,pol)
    local r, k, j, rem;
    rem:=n-m;
    for r in [Maximum(3,last)..QuoInt(rem,2)] do
      if r=last then k:=mult+1; else k:=1; fi;
      j:=m+r+1;
      stamp:=stamp+1; gen[j]:=stamp; maxpart[j]:=r;
      descend(m+r,r,k,len+1,cen*r*k,pol*pr[r]);
    od;
    if rem=last then k:=mult+1; else k:=1; fi;
    stamp:=stamp+1; gen[n+1]:=stamp; maxpart[n+1]:=rem;
    visit(len+1,cen*rem*k,pol,rem);
  end;
  timer:=Runtime();
  for job in assigned do
    p1:=job[1]; p2:=job[2]; left:=n-p1-2*p2;
    if left<0 or left in [1,2] then continue; fi;
    if p1>0 then stamp:=stamp+1; gen[p1+1]:=stamp; maxpart[p1+1]:=1; fi;
    for i in [1..p2] do
      stamp:=stamp+1; gen[p1+2*i+1]:=stamp; maxpart[p1+2*i+1]:=2;
    od;
    z:=fact[p1+1]*fact[p2+1]*2^p2;
    if left=0 then
      if p2>0 then visit(p1+p2,z,pr[1]^p1*pr[2]^(p2-1),2);
      else visit(n,z,pr[1]^(n-1),1); fi;
    else
      descend(n-left,2,p2,p1+p2,z,pr[1]^p1*pr[2]^p2);
    fi;
  od;
  return [stats,plus,minus,hits,kron,scalar,Runtime()-timer];
end;;

# Balance the jobs by counting partitions of the remaining size with parts >= 3.
Jobs72 := function(id, nw)
    local counts, load, p, q, r, idx, ans;
    counts := [1]; Append(counts,ListWithIdenticalEntries(72,0));
    for p in [3..72] do
      for r in [p..72] do counts[r+1] := counts[r+1]+counts[r-p+1]; od;
    od;
    load := ListWithIdenticalEntries(nw,0);
    ans := [];
    for r in [72,71..0] do
      if counts[r+1]=0 then continue; fi;
      for q in [0..QuoInt(72-r,2)] do
        p:=72-r-2*q;
        idx:=Position(load,Minimum(load));
        if idx=id then Add(ans,[p,q]); fi;
        load[idx]:=load[idx]+counts[r+1];
      od;
    od;
    if Sum(load)<>NrPartitions(72) then Error("Bad job counts"); fi;
    return ans;
end;;

Report72 := function(parts)
    local stats, plus, minus, hits, kron, scalar, t, fact, expected, targets, i,
      mon, poly, degs, code, base, shapes, hooks;
    stats := Sum(parts, s->s[1]);
    plus := Sum(parts, s->s[2]); minus := Sum(parts, s->s[3]);
    hits := Sum(parts, s->s[4]); kron := Sum(parts, s->s[5]);
    scalar := Sum(parts, s->s[6]);
    fact := Factorial(72);
    expected := [1,1,0,1,1];
    targets := [[32,29,7,4],[34,25,11,2],[33,27,9,3],[34,26,8,4],[32,28,10,2]];
    mon := (plus-minus)/fact; kron := kron/fact;
    if stats[1]<>NrPartitions(72) or stats[2]<>fact then Error("Class enumeration"); fi;
    if stats{[6..8]}<>[fact,fact,0] then Error("Row orthogonality"); fi;
    if mon<>expected or kron<>expected then Error("Target coefficients"); fi;
    # At T = 2^145 the integer f(1,T,T^3,T^4) encodes its coefficients.
    # Cauchy-Schwarz with the two character norms bounds each by 4^72.
    base := 2^145; code := scalar/fact;
    if not IsInt(code) or code < 0 then Error("Specialization integrality"); fi;
    poly := CoefficientsQadic(code,base);
    if PositionNonZero(poly)<>67 or poly[67]<>4 then Error("Initial form"); fi;
    Append(poly,ListWithIdenticalEntries(4*72+1-Length(poly),0));
    if poly<>Reversed(poly) then Error("Variable reversal"); fi;
    # Compare the identity values with a separate product over diagram cells.
    shapes := [[17,15,13,11,9,7], [19,15,13,11,9,5]];
    degs := List(shapes, a ->
        CharValueSymmetric(72,BetaSet(a),ListWithIdenticalEntries(72,1)));
    hooks := a -> Product([1..Length(a)], i -> Product([1..a[i]], j ->
        a[i]-j + Number(a, row -> row>=j)-i + 1));
    if degs<>List(shapes, a->fact/hooks(a)) then Error("Hook lengths"); fi;
    Print("Dimensions: ",degs[1],"  ",degs[2],"\n");
    Print("Classes: ",stats[1],"\n");
    Print("Nonzero on lambda, mu, both: ",stats[3]," ",stats[4]," ",stats[5],"\n");
    Print("Class mass = 72!, both norms = 1, inner product = 0\n");
    for i in [1..5] do
      t:=targets[i];
      Print("(",t[1],",",t[2],",",t[3],",",t[4],")  monomial = ",mon[i],
        "  Kronecker = ",kron[i],"  nonzero monomial summands = ",hits[i],"\n",
        "  positive mass = ",plus[i],"\n  negative mass = ",minus[i],"\n");
    od;
    Print("Specialization coefficient at t^66 = ",poly[67],"\n");
    Print("Verified f(1,t,t^3,t^4) = 4 t^66 + O(t^67).\n");
end;;

Batch72 := pair -> Check72(Jobs72(pair[1],pair[2]));;

if not IsBound(S72Worker) then
    Report72([Check72(Jobs72(1,1))]);
fi;
