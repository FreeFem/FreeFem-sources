/****************************************************************************/
/* This file is part of FreeFEM.                                            */
/*                                                                          */
/* FreeFEM is free software: you can redistribute it and/or modify          */
/* it under the terms of the GNU Lesser General Public License as           */
/* published by the Free Software Foundation, either version 3 of           */
/* the License, or (at your option) any later version.                      */
/*                                                                          */
/* FreeFEM is distributed in the hope that it will be useful,               */
/* but WITHOUT ANY WARRANTY; without even the implied warranty of           */
/* MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the            */
/* GNU Lesser General Public License for more details.                      */
/*                                                                          */
/* You should have received a copy of the GNU Lesser General Public License */
/* along with FreeFEM. If not, see <http://www.gnu.org/licenses/>.          */
/****************************************************************************/
// SUMMARY : ...
// LICENSE : LGPLv3
// ORG     : LJLL Universite Pierre et Marie Curie, Paris, FRANCE
// AUTHORS : ...
// E-MAIL  : ...

/* clang-format off */
//ff-c++-LIBRARY-dep:
//ff-c++-cpp-dep:
/* clang-format on */

// to compile: ff-c++ bstream.cpp
// WARNING: do not compile under windows
// WARNING long is 8 bytes except on win so with write 8 bytes
// correction  2022/11/03 FH.
#include "ff++.hpp"
#include <cstdio>
#include <unistd.h>
#include <cstdint>
template<size_t sz>
struct swap_bytes
{
    static   char *  swap(char *t)
    {
        throw std::out_of_range("data size");
    }
};
template<>
struct swap_bytes<1>
{
    static inline char *  swap(char *t)
    {
        return t;
    }
};
template<>
struct swap_bytes<2>
{
    static inline char *  swap(char *t)
    {
        std::swap(t[0],t[1]);
        return t;
    }
};
void dumpb(char *t,int sz)
{
    for(int k=0; k< sz; ++k)
    cout << (int) t[k] << " ";
    cout << "\n";
}

template<>
struct swap_bytes<4>
{
    static inline char *  swap(char *t)
    {
        dumpb(t,4);
        std::swap(t[0],t[3]);
        std::swap(t[1],t[2]);
        dumpb(t,4);
        return t;
    }
};
template<>
struct swap_bytes<8>
{
    static   inline char *  swap(char *t)
    {
        std::swap(t[0],t[7]);
        std::swap(t[1],t[6]);
        std::swap(t[2],t[5]);
        std::swap(t[3],t[4]);
        return t;
    }
};

bool islittleendian() { uint32_t i=1,ii = (i <<8); return  ii==256;}
bool isbigendian() {  uint32_t i=1,ii = (i <<8);return  ii!=256;}

template<typename T> T swapbyte(T val) { swap_bytes<sizeof(T)>::swap( reinterpret_cast< char * >( &val));return val;}

template< class T >
class Stream_b {
public:
    Stream_b(T *ff) : f(ff) {}
    
    Stream_b(T **ff) : f(*ff) { ffassert(f); }
    
    Stream_b(const Stream_b &io) : f(io.f) {}
    
    T *f;
};

/*!
 * \brief pto_stream_b
 * \param f T**
 * \return Stream_b<T>
 */
template< class T >
Stream_b< T > pto_stream_b(T **f) {
    return Stream_b< T >(f);
}

/*!
 * \brief to_stream_b
 * \param f T*
 * \return Stream_b<T>
 */
template< class T >
Stream_b< T > to_stream_b(T *f) {
    return Stream_b< T >(f);
}

/*!
 * \brief Read
 * \param io Stream_b<istream> const &
 * \param data T *const &
 * \return istream *
 */
template< class T,class TF=T >
istream *Read(Stream_b< istream > const &io, T *const &data) {
    if(is_same<T,TF>::value)
      io.f->read(reinterpret_cast< char * >(data), sizeof(*data));
    else {
        TF dataf;
        io.f->read(reinterpret_cast< char * >(&dataf), sizeof(dataf));
        *data=dataf;
    }
    return io.f;
}

/*!
 * \brief Read
 * \param io Stream_b<istream> const &
 * \param data KN<T> * const &
 * \return istream *
 */
template< class T ,class TF=T >
istream *Read(Stream_b< istream > const &io, KN< T > *const &data) {
    int64_t n;
    
    io.f->read(reinterpret_cast< char * >(&n), sizeof(int64_t));
    if (verbosity > 0) cout << " read  n =" << n << " " << n * sizeof(sizeof(T)) << " " << endl;
    if (n != data->N( )) {
        data->resize(n);
    }
    
    T *p = *data;
    if(is_same<T,TF>::value)
        io.f->read(reinterpret_cast< char * >(p), n * sizeof(T));
    else {
        TF pf;
        for(int i=0; i< n;++i)
        {
            io.f->read(reinterpret_cast< char * >(&pf),  sizeof(TF));
            p[i]= pf;
        }
    }
    return io.f;
}

/*!
 * \brief Read
 * \param io Stream_b<istream> const &
 * \param data KNM<T> * const &
 * \return istream *
 */
template<class T, class TF=T>
istream *Read(Stream_b<istream> const &io, KNM<T> *const &data) {
    int64_t m, n;
    
    io.f->read(reinterpret_cast<char *>(&n), sizeof(int64_t));
    io.f->read(reinterpret_cast<char *>(&m), sizeof(int64_t));
    
    if (verbosity > 0) 
        cout << "Read matrix of size (" << n << ", " << m << ")" << endl;
    
    data->resize(n, m);
    T *p = *data;

    if (is_same<T, TF>::value) {
        io.f->read(reinterpret_cast<char *>(p), m * n * sizeof(T));
    } else {
        TF pf;
        for (int i = 0; i < m * n; ++i) {
            io.f->read(reinterpret_cast<char *>(&pf), sizeof(TF));
            p[i] = pf;
        }
    }
    
    return io.f;
}   

/*!
 * \brief Write
 * \param io Stream_b<ostream> const &
 * \param data KN<T> * const
 * \return ostream *
 */
template< class T,class TR=T >
ostream *Write(Stream_b< ostream > const &io, KN< T > *const &data) {
    T *p = *data;
    int64_t n = data->N( );
    
    if (verbosity > 0) cout << " write n =" << n << " " << n * sizeof(T) << " " << p << endl;
    io.f->write(reinterpret_cast< const char * >(&n), sizeof(int64_t));
    if(is_same<T,TR>::value)
      io.f->write(reinterpret_cast< const char * >(p), n * sizeof(T));
    else {
        for( long i=0;i< n; ++i)
        {
            TR b= p[i];
            io.f->write(reinterpret_cast< const char * >(&b), sizeof(TR));
    if (verbosity > 5) cout << " write entry " << i << " p[i]=" << p[i] <<  endl;
        }
    }
    return io.f;
}

/*!
 * \brief Write
 * \param io Stream_b<ostream> const &
 * \param data T * const &
 * \return ostream *
 */
template< class T ,class TF>
ostream *Write(Stream_b< ostream > const &io, T *const &data) {
    if(is_same<T,TF>::value)
    io.f->write(reinterpret_cast< const char * >(data), sizeof(*data));
    else {
        TF dataf=*data;
        io.f->write(reinterpret_cast< const char * >(&dataf), sizeof(dataf));
    }
    return io.f;
}

/*!
 * \brief Write
 * \param io Stream_b<ostream> const &
 * \param data T * const &
 * \return ostream *
 */
template< class T,class TF >
ostream *Write(Stream_b< ostream > const &io, T const &data) {
    if(is_same<T,TF>::value)
    io.f->write(reinterpret_cast< const char * >(&data), sizeof(data));
    else {
        TF dataf=data;
        io.f->write(reinterpret_cast< const char * >(&dataf), sizeof(dataf));
    }
    return io.f;
}

/*!
 * \brief Write
 * \param io Stream_b<ostream> const &
 * \param data KNM<T> * const &
 * \return ostream *
 */
template<class T, class TR=T>
ostream *Write(Stream_b<ostream> const &io, KNM<T> *const &data) {
    int64_t m = data->M();
    int64_t n = data->N();
    
    if (verbosity > 0) 
        cout << "Write matrix of size (" << n << ", " << m << ")" << endl;
    
    io.f->write(reinterpret_cast<const char *>(&n), sizeof(int64_t));
    io.f->write(reinterpret_cast<const char *>(&m), sizeof(int64_t));
    
    T *p = *data;
    if (is_same<T, TR>::value) {
        io.f->write(reinterpret_cast<const char *>(p), m * n * sizeof(T));
    } else {
        for (long i = 0; i < m * n; ++i) {
            TR b = p[i];
            io.f->write(reinterpret_cast<const char *>(&b), sizeof(TR));
        }
    }
    
    return io.f;
}

template< class T,class TW >
ostream *Write( ostream * f, T data) {
    TW dataw=data;
    f->write(reinterpret_cast< const char * >(&dataw), sizeof(TW));
    return f;
}
// correction 27/09/24 FH..
template< class T,class TR=T >
istream * Reada( istream * f, KN_<T>  a) {
    if(verbosity>9) cout << " reada " << (a.contiguous() && is_same<T,TR>::value ) << endl;
    if( a.contiguous() && is_same<T,TR>::value )
        f->read(reinterpret_cast<  char * >((T*) a), sizeof(T)*a.N());
    else
    {
        TR b;
        for(long i=0; i<a.N();++i)
        {
            f->read(reinterpret_cast<  char * >(&b), sizeof(TR));
            a[i]=b;
            if(i<256 && (verbosity>19))
                cout << "Reada cmp " << i << " "<< b << " " << a[i]<< endl;
        }
       
    }
   return f;
}

template< class T, class TR >
istream * Read( istream * f, T * data) {
    TR datar;
    f->read(reinterpret_cast<  char * >(&datar), sizeof(TR));
    *data = datar;
    return f;
}
template< class T, class TR >
istream * readswapbyte( istream * f, T * data) {
    TR datar;
    f->read(reinterpret_cast<  char * >(&datar), sizeof(TR));
    datar=  swapbyte(datar);
    *data = datar;
    return f;
}

/*!
 * \brief init k
 * \param io Stream_b<ostream> const &
 * \param data T * const &
 * \return ostream *
 */
template< class K ,class KF=K>
void initK( ) {
    typedef Stream_b< ostream > OB;
    typedef Stream_b< istream > IB;
    Add< IB >("(", "", new OneOperator2_< istream *, IB, K * >(Read<K,KF>));
    Add< OB >("(", "", new OneOperator2_< ostream *, OB, K * >(10,Write<K,KF>));
    Add< OB >("(", "", new OneOperator2_< ostream *, OB, K >(Write<K,KF>));
    Add< IB >("(", "", new OneOperator2_< istream *, IB, KN< K > * >(Read<K,KF>));
    Add< OB >("(", "", new OneOperator2_< ostream *, OB, KN< K > * >(Write<K,KF>));
    Add< IB >("(", "", new OneOperator2_<istream *, IB, KNM<K> * >(Read<K,KF>));
    Add< OB >("(", "", new OneOperator2_<ostream *, OB, KNM<K> * >(Write<K,KF>));
}

static void inittt( ) {
    typedef Stream_b< ostream > OB;
    typedef Stream_b< istream > IB;
    Dcl_Type< OB >( );
    Dcl_Type< IB >( );
    
    Add< istream ** >("read", ".", new OneOperator1< IB, istream ** >(pto_stream_b< istream >));
    Add< ostream ** >("write", ".", new OneOperator1< OB, ostream ** >(pto_stream_b< ostream >));
    initK< long,int64_t >( );
    initK< double >( );
    initK< complex< double > >( );
    
    Global.Add("read", "(",
               new OneOperator2<istream *,istream *,Complex*>(Read<Complex,Complex>) ,
               new OneOperator2<istream *,istream *,double*>(Read<double,double>) ,
               new OneOperator2<istream *,istream *,long*>(Read<long,int64_t>),
               new OneOperator2<istream *,istream *,KN_<Complex> >(Reada<Complex>) ,
               new OneOperator2<istream *,istream *,KN_<double> >(Reada<double>) ,
               new OneOperator2<istream *,istream *,KN_<long> >(Reada<long,int64_t>)
               );
    
    Global.Add("readswapbyte", "(",
               new OneOperator2<istream *,istream *,double*>(readswapbyte<double,double>) ,
               new OneOperator2<istream *,istream *,long*>(readswapbyte<long,int64_t>)
               );
    Global.Add("readint", "(",
               new OneOperator2<istream *,istream *,long*>(Read<long,int>),
               new OneOperator2<istream *,istream *,KN_<long> >(Reada<long,int>),
               new OneOperator2<istream *,istream *,KN_<double> >(Reada<double,int>) 
               );
    Global.Add("readshort", "(",
               new OneOperator2<istream *,istream *,long*>(Read<long,short>),
               new OneOperator2<istream *,istream *,KN_<double> >(Reada<double,short>) ,
               new OneOperator2<istream *,istream *,KN_<long> >(Reada<long,short>)

               );
    Global.Add("readfloat", "(",
               new OneOperator2<istream *,istream *,double*>(Read<double,float>)
               );
    Global.Add("writeint", "(",
               new OneOperator2<ostream *,ostream *,long>(Write<long,int>)
               );
    Global.Add("writefloat", "(",
               new OneOperator2<ostream *,ostream *,double>(Write<double,float>)
               );
    Global.Add("readintswapbyte", "(",
               new OneOperator2<istream *,istream *,long*>(readswapbyte<long,int>)
               );
    
    if(verbosity> 9)
        cout << "\n islittleendian =" <<  islittleendian() << endl
        << " or  isbigeendian =" <<  isbigendian() << " sizeof long = "<< sizeof(long) << endl;
}

LOADFUNC(inittt);
