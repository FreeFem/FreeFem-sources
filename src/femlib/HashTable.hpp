




inline size_t rotl(size_t value, int shift) {
    return (value << shift) | (value >> (sizeof(value) * 8 - shift));
}
template<typename T,int N>
struct SortArray {
};

template<typename T>
struct SortArray<T,1> {
  T v[1];

SortArray(T *a,int * sens=nullptr)
    {
        v[0]=a[0];
        if(sens) *sens =1;
    }
  SortArray(const T& a0)
  { 
    v[0]=a0;
  }
  SortArray(){}
  bool operator == (const SortArray<T,1> & t)  const
  {  return v[0] == t.v[0]  ;}
  bool operator<(const SortArray<T,1> & t)  const 
  {  return v[0] < t.v[0]  ;}  
  size_t hash() const {return (size_t) v[0];}
};


template<typename T>
struct SortArray<T,2> {
  //  using std::swap;
  T v[2];

    SortArray(T *a,int * sens=nullptr)
    { int s=1;
    v[0]=a[0];
    v[1]=a[1];
    if(v[0]>v[1]) s=-s,swap(v[0],v[1]);
    if(sens) *sens=s;
  }

  SortArray(const T& a0,const T &a1)
  { 
    v[0]=a0;
    v[1]=a1;
    if(v[0]>v[1]) swap(v[0],v[1]);
  }
  SortArray(){}
  bool operator == (const SortArray<T,2> & t)  const
  {  return v[0] == t.v[0] && v[1] == t.v[1] ;}
    bool operator<(const SortArray<T,2> & t)  const 
    {  return v[0] != t.v[0] ? v[0] < t.v[0] : v[1] < t.v[1] ;}  
  // Edges of a fan and boundary faces in BuildDFNumbering can share the first index.
  size_t hash() const {return (size_t) v[0] + 257UL * (size_t) v[1];}
};


template<typename T>
struct SortArray<T,3> {
  T v[3];
  SortArray(T *a,int *sens=nullptr)
  {
      int s=1;
    v[0]=a[0];
    v[1]=a[1];
    v[2]=a[2];
    if(v[0]>v[1]) s=-s,swap(v[0],v[1]);
    if(v[1]>v[2]) { 
      s=-s,swap(v[1],v[2]);
      if(v[0]>v[1]) s=-s,swap(v[0],v[1]);
    ASSERTION(v[0] <= v[1] && v[1] <= v[2] );
    }
   if(sens) *sens=s;
  }
  
  SortArray(){}
  bool operator == (const SortArray<T,3> & t)  const
  {  return v[0] == t.v[0] && v[1] == t.v[1]  && v[2] == t.v[2] ;}
    
  bool operator<(const SortArray<T,3> & t)  const 
    {  return v[0] != t.v[0] ? v[0] < t.v[0] :
           ( v[1] != t.v[1] ? v[1] < t.v[1] :  v[2] < t.v[2] );}  
 //size_t hash() const {return (size_t) v[0] + rotl(v[1],2) * rotl(v[2],4) ;}
    size_t hash() const {return (size_t) v[0]  +  257LU*(size_t) v[1] +   49993LU*(size_t) v[2] ;}

 // size_t hash() const {return (size_t) v[0];}
};

template<typename T>
struct SortArray<T,4> {
    T v[4];
    SortArray(T *a,int *sens=nullptr)
    {
        int s=1;
        v[0]=a[0];
        v[1]=a[1];
        v[2]=a[2];
        v[3]=a[3];
        if(v[0]>v[1]) s=-s,swap(v[0],v[1]);
        if(v[1]>v[2]) {
            s=-s,swap(v[1],v[2]);
            if(v[0]>v[1]) s=-s,swap(v[0],v[1]);
        }
        if(v[2]>v[3]) {
            s=-s,swap(v[3],v[2]);
            if(v[1]>v[2]) s=-s,swap(v[1],v[2]);
            if(v[0]>v[1]) s=-s,swap(v[0],v[1]);
        }

        ASSERTION(v[0] <= v[1] && v[1] <= v[2]  && v[2] <= v[3]);

        if(sens) *sens=s;
    }
    
    SortArray(){}
    bool operator == (const SortArray<T,4> & t)  const
    {  return v[0] == t.v[0] && v[1] == t.v[1]  && v[2] == t.v[2]  && v[3] == t.v[3] ;}
    
    bool operator<(const SortArray<T,4> & t)  const
    {  return v[0] != t.v[0] ? v[0] < t.v[0] :
        ( v[1] != t.v[1] ? v[1] < t.v[1] :
        ( v[2] !=  t.v[2] ? v[2] < t.v[2]: v[3] < t.v[3] ));}
 
//   size_t hash() const {return (size_t) v[0] + rotl(v[1],2) + rotl(v[2],4) + rotl(v[3],6);}
    size_t hash() const {return (size_t) v[0]  +  257LU*(size_t) v[1] +   66067LU*(size_t) v[2] +16974611LU*(size_t) v[3] ;}

  
};
template<typename T,int N>
ostream & operator<<(ostream & f,const SortArray<T,N> & item)
{ 
    for (int i=0;i<N;++i) f << " " << item.v[i];
    return f;
}

template<typename T,int N>
bool commonValue(const SortArray<T,N> & t) {
    for(int i=1;i<N;i++)
        if(t.v[i-1]==t.v[i])
            return true;
    return false;
}

// For pairs (i,i+c) the hash advances by 258, and for (c,i) it advances by 257.
// Avoid a common factor with either stride. Other key types keep their requested size.
template<class K> struct HashTableBuckets {
  static size_t count(size_t n) { return n; }
};
template<class T> struct HashTableBuckets<SortArray<T,2> > {
  static size_t count(size_t n) {
    size_t p = n | 1;
    while (p % 3 == 0 || p % 43 == 0 || p % 257 == 0) p += 2;
    return p;
  }
};

// Alternative hash used when a particular numbering still gives long chains.
template<class K> inline unsigned long long HashKey2(const K & k) { return (unsigned long long) k.hash(); }
template<class T> inline unsigned long long HashKey2(const SortArray<T,2> & k)
{ return ((unsigned long long) k.v[0] << 32) ^ (unsigned long long) k.v[1]; }
template<class T> inline unsigned long long HashKey2(const SortArray<T,3> & k)
{ return ((unsigned long long) k.v[0] << 42) ^ ((unsigned long long) k.v[1] << 21) ^ (unsigned long long) k.v[2]; }
template<class T> inline unsigned long long HashKey2(const SortArray<T,4> & k)
{ return ((unsigned long long) k.v[0] << 48) ^ ((unsigned long long) k.v[1] << 32) ^ ((unsigned long long) k.v[2] << 16)
         ^ (unsigned long long) k.v[3]; }

template<class K,class V>
class HashTable {
public:
  struct   nKV { size_t next; K k; V v;
    nKV(){} };
  typedef nKV *iterator;
  size_t n,nx,nk,ncol,nfind;
  size_t * head;
  nKV * t;
  static const  size_t endhash= (size_t) -1; 
  // Measure work in key comparisons so a few long chains trigger a check early.
  // Allow for the average bucket load before redistributing with HashKey2.
  // Doubling the comparison budget limits repeated rebuilds. Only chains change,
  // so iterators and the insertion order of equal keys are preserved.
  static const size_t comparisonMargin = 8;
  unsigned long long mul;    // 0 (not spread), then a random odd multiplier
  size_t wfind0, wcol0, comparisonBudget;
  size_t bucket(const K & key) const
  {
    if (__builtin_expect(mul == 0, 1)) return key.hash() % nk;    // the usual case: not spread
    unsigned long long x = HashKey2(key) * mul;
    return (size_t) ((x ^ (x >> 32)) % nk);
  }
  void spread()
  {
    static unsigned long long count = 0;
    unsigned long long z = (unsigned long long) (size_t) this + 0x9E3779B97F4A7C15ULL * (++count) + mul;
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;    // splitmix64
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    z ^= z >> 31;
    mul = z | 1ULL;
    comparisonBudget *= 2;
    for (size_t j=0;j<nk;++j) head[j]=endhash;
    for (size_t i=0;i<n;++i)    // in the order of insertion: the chains keep the same order of equal keys
      {
        size_t k = bucket(t[i].k);
        t[i].next=head[k];
        head[k]=i;
      }
  }
  
  HashTable(size_t nnx,size_t nnk)
    :    n(0),nx(nnx),nk(HashTableBuckets<K>::count(nnk)),ncol(0),nfind(0),
	 head(new size_t[nk]),t(new nKV[nx])
  {  reset();}
  
  void reset() 
  {
    n=0;
    ncol=0;
    mul=0;
    wfind0=nfind;
    wcol0=ncol;
    comparisonBudget = 1024 * comparisonMargin;
    for (size_t j=0;j<nk;++j) 
      head[j]=endhash;
  }
  
  nKV *  find(const K & key)
  { 
    // Periodic matching inserts all keys first, then may have only successful lookups.
    // Check the completed window before searching so a hit cannot bypass the check.
    if (__builtin_expect(ncol - wcol0 >= comparisonBudget, 0))
      {
        // A full tetrahedral adjacency table holds about twelve faces per bucket.
        // Looking up the oldest boundary faces can traverse a whole well-balanced chain.
        const size_t limit = n / nk + comparisonMargin;
        if (ncol - wcol0 > limit * (nfind - wfind0)) spread();
        wfind0=nfind;
        wcol0=ncol;
      }
    nfind++;
    for (size_t k=head[bucket(key)];k!=endhash;k=t[k].next)
      {
	++ncol;
	if(key == t[k].k) return t+k;
      }
    return nullptr;
  } 
    // add FH  21 avril 2009
  size_t  operator()(nKV * p) { return p ? p-t : n;}
    
  iterator end(){ return t+n;}
  iterator begin(){ return t;}
    
  nKV *add(const K & key,const V & v)
  {
    size_t k =bucket(key);
    assert(n<nx);
    t[n].v = v;
    t[n].k = key;
    t[n].next=head[k];
    head[k]=n;    
    return t+ n++;
  }    
  
  V & operator[](const K & key) 
  {
    nKV *p = find(key);
    if(p) return p->v;
    else return t[add(key,V())].v;
  }
  ~HashTable()
  {
    if(nfind && verbosity>4)
      cout << "    ~HashTable:   Cas moyen : " << (double) ncol/ nfind << endl;
    delete [] head;
    delete [] t;
  }

  //  pas de copie ....
private:
  HashTable(const HashTable&);
  void operator=(const HashTable&);
};
