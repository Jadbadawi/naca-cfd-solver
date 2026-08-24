#include <iostream>
#include <fstream>
#include <sstream>
#include <vector>
#include <string>
#include <cmath>
#include <iomanip>
#include <algorithm>
#include <limits>
#include <stdexcept>

using std::vector;
using std::string;

struct Vec2 { double x=0.0, y=0.0; };
Vec2 operator+(const Vec2&a,const Vec2&b){return{a.x+b.x,a.y+b.y};}
Vec2 operator-(const Vec2&a,const Vec2&b){return{a.x-b.x,a.y-b.y};}
Vec2 operator-(const Vec2&a){return{-a.x,-a.y};}
Vec2 operator*(double s,const Vec2&a){return{s*a.x,s*a.y};}
Vec2 operator*(const Vec2&a,double s){return s*a;}
Vec2 operator/(const Vec2&a,double s){return{a.x/s,a.y/s};}
double dot(const Vec2&a,const Vec2&b){return a.x*b.x+a.y*b.y;}
double cross(const Vec2&a,const Vec2&b){return a.x*b.y-a.y*b.x;}
double mag(const Vec2&a){return std::sqrt(dot(a,a));}
bool finiteNumber(double x){return std::isfinite(x);}

enum class BoundaryType{INTERIOR,WALL,FARFIELD};
struct Face{
    int id=-1, owner=-1, neighbour=-1;
    Vec2 A,B,centre,S;
    double length=0.0;
    BoundaryType type=BoundaryType::INTERIOR;
};
struct Cell{
    int id=-1,i=0,j=0;
    Vec2 centre;
    double area=0.0;
    double u=0.0,v=0.0,p=0.0;
    double k=0.0,omega=0.0,mut=0.0;
    double F1=0.0,F2=0.0,Sstrain=0.0,S2=0.0,Pk=0.0;
    double sigmaK=1.0,sigmaW=0.856,beta=0.0828,gamma=0.44;
    double wallDistance=1.0;
    double aPu=1.0,aPv=1.0,dU=0.0,dV=0.0;
    vector<int> faceIDs;
};
struct Mesh{int Ni=0,Nj=0,Nc=0,Nr=0; vector<Cell>cells; vector<Face>faces;};

void polygonAreaAndCentroid(const vector<Vec2>&v,double&area,Vec2&c){
    double A2=0,Cx=0,Cy=0;
    for(size_t k=0;k<v.size();++k){const Vec2&A=v[k];const Vec2&B=v[(k+1)%v.size()];double q=cross(A,B);A2+=q;Cx+=(A.x+B.x)*q;Cy+=(A.y+B.y)*q;}
    if(std::abs(A2)<1e-30) throw std::runtime_error("Degenerate cell");
    c={Cx/(3*A2),Cy/(3*A2)}; area=0.5*std::abs(A2);
}
Face makeFace(int id,int owner,int neighbour,const Vec2&A,const Vec2&B,const Vec2&ownerC,BoundaryType type){
    Face f;f.id=id;f.owner=owner;f.neighbour=neighbour;f.type=type;f.A=A;f.B=B;f.centre=0.5*(A+B);Vec2 e=B-A;Vec2 S={e.y,-e.x};if(dot(S,f.centre-ownerC)<0)S=-S;f.S=S;f.length=mag(S);return f;
}
vector<vector<Vec2>> readGrid(const string&fn,int&Ni,int&Nj){
    std::ifstream file(fn); if(!file) throw std::runtime_error("Could not open "+fn);
    struct R{int i,j;double x,y;};vector<R>rs;string line;std::getline(file,line);int mi=-1,mj=-1;
    while(std::getline(file,line)){if(line.empty())continue;std::stringstream ss(line);string t;vector<string>v;while(std::getline(ss,t,','))v.push_back(t);if(v.size()<4)continue;R r{std::stoi(v[0]),std::stoi(v[1]),std::stod(v[2]),std::stod(v[3])};rs.push_back(r);mi=std::max(mi,r.i);mj=std::max(mj,r.j);}Ni=mi+1;Nj=mj+1;
    vector<vector<Vec2>>g(Ni,vector<Vec2>(Nj));vector<vector<bool>>found(Ni,vector<bool>(Nj,false));for(auto&r:rs){g[r.i][r.j]={r.x,r.y};found[r.i][r.j]=true;}for(int i=0;i<Ni;++i)for(int j=0;j<Nj;++j)if(!found[i][j])throw std::runtime_error("Missing grid node");return g;
}
int cellID(int i,int j,int Nr){return i*Nr+j;}
double pointSegmentDistance(const Vec2&p,const Vec2&a,const Vec2&b){Vec2 ab=b-a;double d=dot(ab,ab);if(d<1e-30)return mag(p-a);double t=std::clamp(dot(p-a,ab)/d,0.0,1.0);Vec2 q=a+t*ab;return mag(p-q);}

Mesh buildMesh(const string&fn,double Uinf,double Vinf,double kInf,double wInf,double mutInf){
    Mesh m;auto g=readGrid(fn,m.Ni,m.Nj);m.Nc=m.Ni;m.Nr=m.Nj-1;m.cells.resize(m.Nc*m.Nr);
    for(int i=0;i<m.Nc;++i){int in=(i+1)%m.Nc;for(int j=0;j<m.Nr;++j){int id=cellID(i,j,m.Nr);vector<Vec2>v={g[i][j],g[in][j],g[in][j+1],g[i][j+1]};Cell&c=m.cells[id];c.id=id;c.i=i;c.j=j;polygonAreaAndCentroid(v,c.area,c.centre);c.u=Uinf;c.v=Vinf;c.k=kInf;c.omega=wInf;c.mut=mutInf;}}
    for(int i=0;i<m.Nc;++i){int in=(i+1)%m.Nc;for(int j=0;j<m.Nr;++j){int P=cellID(i,j,m.Nr),N=cellID(in,j,m.Nr),fid=m.faces.size();m.faces.push_back(makeFace(fid,P,N,g[in][j],g[in][j+1],m.cells[P].centre,BoundaryType::INTERIOR));m.cells[P].faceIDs.push_back(fid);m.cells[N].faceIDs.push_back(fid);}}
    for(int i=0;i<m.Nc;++i){int in=(i+1)%m.Nc;for(int j=0;j<m.Nr-1;++j){int P=cellID(i,j,m.Nr),N=cellID(i,j+1,m.Nr),fid=m.faces.size();m.faces.push_back(makeFace(fid,P,N,g[i][j+1],g[in][j+1],m.cells[P].centre,BoundaryType::INTERIOR));m.cells[P].faceIDs.push_back(fid);m.cells[N].faceIDs.push_back(fid);}}
    for(int i=0;i<m.Nc;++i){int in=(i+1)%m.Nc;int P=cellID(i,0,m.Nr),fid=m.faces.size();m.faces.push_back(makeFace(fid,P,-1,g[i][0],g[in][0],m.cells[P].centre,BoundaryType::WALL));m.cells[P].faceIDs.push_back(fid);}
    for(int i=0;i<m.Nc;++i){int in=(i+1)%m.Nc;int P=cellID(i,m.Nr-1,m.Nr),fid=m.faces.size();m.faces.push_back(makeFace(fid,P,-1,g[i][m.Nj-1],g[in][m.Nj-1],m.cells[P].centre,BoundaryType::FARFIELD));m.cells[P].faceIDs.push_back(fid);}
    vector<const Face*> walls;for(auto&f:m.faces)if(f.type==BoundaryType::WALL)walls.push_back(&f);
    for(Cell&c:m.cells){double d=std::numeric_limits<double>::max();for(auto*wf:walls)d=std::min(d,pointSegmentDistance(c.centre,wf->A,wf->B));c.wallDistance=d;}
    return m;
}

Vec2 localS(const Face&f,int cid){if(f.owner==cid)return f.S;if(f.neighbour==cid)return -f.S;throw std::runtime_error("Bad connectivity");}
int otherCell(const Face&f,int cid){if(f.owner==cid)return f.neighbour;if(f.neighbour==cid)return f.owner;return -1;}
double ownerWeight(const Mesh&m,const Face&f){const Cell&P=m.cells[f.owner],&N=m.cells[f.neighbour];double dP=mag(f.centre-P.centre),dN=mag(f.centre-N.centre);return dP+dN<1e-30?0.5:dN/(dP+dN);}
void faceDecomp(const Mesh&m,const Face&f,int cid,Vec2&E,Vec2&T,Vec2&d){const Cell&P=m.cells[cid];Vec2 S=localS(f,cid);d=(f.type==BoundaryType::INTERIOR)?m.cells[otherCell(f,cid)].centre-P.centre:f.centre-P.centre;double ds=dot(d,S);if(ds<=1e-20)throw std::runtime_error("Bad face geometry");E=(dot(S,S)/ds)*d;T=S-E;}

double faceInterp(const Mesh&m,const Face&f,int cid,double p,double n){double ow=ownerWeight(m,f);double wP=(f.owner==cid)?ow:1.0-ow;return wP*p+(1.0-wP)*n;}

vector<Vec2> scalarGradient(const Mesh&m,const vector<double>&phi,const vector<double>&wallValues,double farValue){
    vector<Vec2>g(m.cells.size(),{0,0});
    for(const Cell&P:m.cells){Vec2 sum{0,0};for(int fid:P.faceIDs){const Face&f=m.faces[fid];Vec2 S=localS(f,P.id);double pf=phi[P.id];if(f.type==BoundaryType::INTERIOR){int N=otherCell(f,P.id);pf=faceInterp(m,f,P.id,phi[P.id],phi[N]);}else if(f.type==BoundaryType::WALL)pf=wallValues[f.id];else pf=farValue;sum=sum+pf*S;}g[P.id]=sum/P.area;}return g;
}
vector<Vec2> pressureGradient(const Mesh&m){vector<Vec2>g(m.cells.size(),{0,0});for(const Cell&P:m.cells){Vec2 sum{0,0};for(int fid:P.faceIDs){const Face&f=m.faces[fid];Vec2 S=localS(f,P.id);double pf=P.p;if(f.type==BoundaryType::INTERIOR){int N=otherCell(f,P.id);pf=faceInterp(m,f,P.id,P.p,m.cells[N].p);}sum=sum+pf*S;}g[P.id]=sum/P.area;}return g;}
Vec2 correctedBoundaryGradient(const Vec2&gc,const Vec2&d,double phiP,double phiB){double d2=dot(d,d);if(d2<1e-30)return gc;double q=((phiB-phiP)-dot(gc,d))/d2;return gc+q*d;}
Vec2 faceGrad(const Mesh&m,const Face&f,int cid,const vector<double>&phi,const vector<Vec2>&g,const vector<double>&wallValues,double farValue){const Cell&P=m.cells[cid];if(f.type==BoundaryType::INTERIOR){int N=otherCell(f,cid);double ow=ownerWeight(m,f);double wP=(f.owner==cid)?ow:1.0-ow;return wP*g[cid]+(1.0-wP)*g[N];}double b=(f.type==BoundaryType::WALL)?wallValues[f.id]:farValue;return correctedBoundaryGradient(g[cid],f.centre-P.centre,phi[cid],b);}

double gammaFace(const Mesh&m,const Face&f,int cid,const vector<double>&gammaCell,double gammaWall,double gammaFar){if(f.type==BoundaryType::WALL)return gammaWall;if(f.type==BoundaryType::FARFIELD)return gammaFar;int N=otherCell(f,cid);return faceInterp(m,f,cid,gammaCell[cid],gammaCell[N]);}
double conductance(const Mesh&m,const Face&f,int cid,double gamma){Vec2 E,T,d;faceDecomp(m,f,cid,E,T,d);Vec2 S=localS(f,cid);return gamma*dot(S,S)/dot(d,S);}

vector<double> omegaWallValues(const Mesh&m,double nu){const double beta1=0.075;vector<double>w(m.faces.size(),0.0);for(const Face&f:m.faces)if(f.type==BoundaryType::WALL){double y=std::max(m.cells[f.owner].wallDistance,1e-12);w[f.id]=60.0*nu/(beta1*y*y);}return w;}

void updateSST(Mesh&m,double rho,double mu,double Uinf,double Vinf,double kInf,double wInf,double mutMaxRatio){
    const double betaStar=0.09,a1=0.31,sigmaK1=0.85,sigmaK2=1.0,sigmaW1=0.5,sigmaW2=0.856,beta1=0.075,beta2=0.0828,gamma1=5.0/9.0,gamma2=0.44;
    double nu=mu/rho;vector<double>u(m.cells.size()),v(m.cells.size()),k(m.cells.size()),w(m.cells.size()),zero(m.faces.size(),0.0),wWall=omegaWallValues(m,nu);
    for(const Cell&c:m.cells){u[c.id]=c.u;v[c.id]=c.v;k[c.id]=std::max(c.k,1e-14);w[c.id]=std::max(c.omega,1e-10);}
    auto gu=scalarGradient(m,u,zero,Uinf),gv=scalarGradient(m,v,zero,Vinf),gk=scalarGradient(m,k,zero,kInf),gw=scalarGradient(m,w,wWall,wInf);
    for(Cell&c:m.cells){double Sxx=gu[c.id].x,Syy=gv[c.id].y,Sxy=0.5*(gu[c.id].y+gv[c.id].x);c.S2=2.0*(Sxx*Sxx+Syy*Syy+2.0*Sxy*Sxy);c.Sstrain=std::sqrt(std::max(c.S2,0.0));double y=std::max(c.wallDistance,1e-12),kk=std::max(c.k,1e-14),ww=std::max(c.omega,1e-10);double CD=std::max(2.0*rho*sigmaW2/ww*dot(gk[c.id],gw[c.id]),1e-20);double a=std::sqrt(kk)/(betaStar*ww*y),b=500.0*nu/(y*y*ww),cc=4.0*rho*sigmaW2*kk/(CD*y*y);double arg1=std::min(std::max(a,b),cc);arg1=std::min(arg1,1e6);c.F1=std::tanh(std::pow(arg1,4.0));double arg2=std::max(2.0*std::sqrt(kk)/(betaStar*ww*y),500.0*nu/(y*y*ww));arg2=std::min(arg2,1e6);c.F2=std::tanh(arg2*arg2);c.sigmaK=c.F1*sigmaK1+(1-c.F1)*sigmaK2;c.sigmaW=c.F1*sigmaW1+(1-c.F1)*sigmaW2;c.beta=c.F1*beta1+(1-c.F1)*beta2;c.gamma=c.F1*gamma1+(1-c.F1)*gamma2;double denom=std::max(a1*ww,c.Sstrain*c.F2);double mut=(denom>1e-30)?rho*a1*kk/denom:0.0;c.mut=std::clamp(mut,0.0,mutMaxRatio*mu);c.Pk=std::min(c.mut*c.S2,10.0*betaStar*rho*kk*ww);}
}

vector<double> initialFlux(const Mesh&m,double rho,double Uinf,double Vinf){vector<double>F(m.faces.size(),0.0);Vec2 U{Uinf,Vinf};for(const Face&f:m.faces)F[f.id]=(f.type==BoundaryType::WALL)?0.0:rho*dot(U,f.S);return F;}

// Limited linear-upwind reconstruction used as a deferred correction.
// The implicit matrix remains first-order upwind for robustness, while
// the explicit source drives the converged solution to second-order
// linear-upwind accuracy away from extrema.
double limitedLinearUpwindFaceValue(const Mesh&m,const Face&f,int cid,double F,
                                    const vector<double>&phi,const vector<Vec2>&grad){
    if(f.type!=BoundaryType::INTERIOR) return phi[cid];
    int N=otherCell(f,cid);
    int up=(F>=0.0)?cid:N;
    double raw=phi[up]+dot(grad[up],f.centre-m.cells[up].centre);
    double lo=std::min(phi[cid],phi[N]);
    double hi=std::max(phi[cid],phi[N]);
    return std::clamp(raw,lo,hi);
}

// Build a sensible face-flux field from a restart velocity field.
vector<double> restartFluxFromVelocity(const Mesh&m,double rho,double Uinf,double Vinf){
    vector<double>F(m.faces.size(),0.0);
    for(const Face&f:m.faces){
        if(f.type==BoundaryType::WALL){F[f.id]=0.0;continue;}
        if(f.type==BoundaryType::FARFIELD){F[f.id]=rho*(Uinf*f.S.x+Vinf*f.S.y);continue;}
        const Cell&P=m.cells[f.owner],&N=m.cells[f.neighbour];
        double wP=ownerWeight(m,f),wN=1.0-wP;
        Vec2 Uf{wP*P.u+wN*N.u,wP*P.v+wN*N.v};
        F[f.id]=rho*dot(Uf,f.S);
    }
    return F;
}

bool loadRestart(Mesh&m,const string&fn){
    std::ifstream file(fn);
    if(!file) return false;
    string line;
    if(!std::getline(file,line)) return false;
    std::stringstream hs(line);string token;vector<string>h;
    while(std::getline(hs,token,','))h.push_back(token);
    auto idx=[&](const string&name){for(size_t i=0;i<h.size();++i)if(h[i]==name)return (int)i;return -1;};
    int iID=idx("cell_id"),iU=idx("u"),iV=idx("v"),iP=idx("p"),iK=idx("k"),iW=idx("omega");
    if(iID<0||iU<0||iV<0||iP<0||iK<0||iW<0) return false;
    vector<bool>seen(m.cells.size(),false);int count=0;
    while(std::getline(file,line)){
        if(line.empty())continue;
        std::stringstream ss(line);vector<string>v;
        while(std::getline(ss,token,','))v.push_back(token);
        int need=std::max({iID,iU,iV,iP,iK,iW});
        if((int)v.size()<=need)continue;
        int id=std::stoi(v[iID]);
        if(id<0||id>=(int)m.cells.size())continue;
        Cell&c=m.cells[id];
        c.u=std::stod(v[iU]);c.v=std::stod(v[iV]);c.p=std::stod(v[iP]);
        c.k=std::max(std::stod(v[iK]),1e-14);c.omega=std::max(std::stod(v[iW]),1e-10);
        if(!seen[id]){seen[id]=true;++count;}
    }
    return count==(int)m.cells.size();
}

double momentumSweepsFn(Mesh&m,const vector<double>&massFlux,double rho,double mu,double Uinf,double Vinf,double mutInf,double alpha,int sweeps,double secondOrderBlend){
    double maxChange=0;vector<double>zero(m.faces.size(),0.0);
    for(int sw=0;sw<sweeps;++sw){
        auto gp=pressureGradient(m);vector<double>gamma(m.cells.size());for(const Cell&c:m.cells)gamma[c.id]=mu+c.mut;

        vector<double>u(m.cells.size());for(const Cell&c:m.cells)u[c.id]=c.u;auto gu=scalarGradient(m,u,zero,Uinf);
        for(Cell&P:m.cells){
            double aP0=0,nb=0,src=-gp[P.id].x*P.area;
            for(int fid:P.faceIDs){
                const Face&f=m.faces[fid];double F=(f.owner==P.id)?massFlux[fid]:-massFlux[fid];
                double gf=gammaFace(m,f,P.id,gamma,mu,mu+mutInf);double D=conductance(m,f,P.id,gf);
                Vec2 E,T,d;faceDecomp(m,f,P.id,E,T,d);src+=gf*dot(faceGrad(m,f,P.id,u,gu,zero,Uinf),T);
                if(f.type==BoundaryType::INTERIOR){
                    int N=otherCell(f,P.id);double aN=D+std::max(-F,0.0);aP0+=D+std::max(F,0.0);nb+=aN*m.cells[N].u;
                    double phiUp=(F>=0.0)?u[P.id]:u[N];
                    double phiHO=limitedLinearUpwindFaceValue(m,f,P.id,F,u,gu);
                    src-=secondOrderBlend*F*(phiHO-phiUp);
                }else if(f.type==BoundaryType::WALL){aP0+=D;}
                else{aP0+=D+std::max(F,0.0);src+=(D+std::max(-F,0.0))*Uinf;}
            }
            if(aP0<=1e-30)throw std::runtime_error("Bad u diagonal");
            double old=P.u,aP=aP0/alpha,newv=(nb+src+(1-alpha)/alpha*aP0*old)/aP;
            if(!finiteNumber(newv))throw std::runtime_error("u diverged");P.u=newv;P.aPu=aP;P.dU=P.area/aP;maxChange=std::max(maxChange,std::abs(newv-old));
        }

        vector<double>v(m.cells.size());for(const Cell&c:m.cells)v[c.id]=c.v;auto gv=scalarGradient(m,v,zero,Vinf);
        for(Cell&P:m.cells){
            double aP0=0,nb=0,src=-gp[P.id].y*P.area;
            for(int fid:P.faceIDs){
                const Face&f=m.faces[fid];double F=(f.owner==P.id)?massFlux[fid]:-massFlux[fid];
                double gf=gammaFace(m,f,P.id,gamma,mu,mu+mutInf);double D=conductance(m,f,P.id,gf);
                Vec2 E,T,d;faceDecomp(m,f,P.id,E,T,d);src+=gf*dot(faceGrad(m,f,P.id,v,gv,zero,Vinf),T);
                if(f.type==BoundaryType::INTERIOR){
                    int N=otherCell(f,P.id);double aN=D+std::max(-F,0.0);aP0+=D+std::max(F,0.0);nb+=aN*m.cells[N].v;
                    double phiUp=(F>=0.0)?v[P.id]:v[N];
                    double phiHO=limitedLinearUpwindFaceValue(m,f,P.id,F,v,gv);
                    src-=secondOrderBlend*F*(phiHO-phiUp);
                }else if(f.type==BoundaryType::WALL){aP0+=D;}
                else{aP0+=D+std::max(F,0.0);src+=(D+std::max(-F,0.0))*Vinf;}
            }
            if(aP0<=1e-30)throw std::runtime_error("Bad v diagonal");
            double old=P.v,aP=aP0/alpha,newv=(nb+src+(1-alpha)/alpha*aP0*old)/aP;
            if(!finiteNumber(newv))throw std::runtime_error("v diverged");P.v=newv;P.aPv=aP;P.dV=P.area/aP;maxChange=std::max(maxChange,std::abs(newv-old));
        }
    }
    return maxChange;
}

vector<double> rhieChow(const Mesh&m,double rho,double Uinf,double Vinf){vector<double>F(m.faces.size(),0.0);auto gp=pressureGradient(m);for(const Face&f:m.faces){if(f.type==BoundaryType::WALL){F[f.id]=0;continue;}if(f.type==BoundaryType::FARFIELD){F[f.id]=rho*(Uinf*f.S.x+Vinf*f.S.y);continue;}const Cell&P=m.cells[f.owner],&N=m.cells[f.neighbour];double wP=ownerWeight(m,f),wN=1-wP;Vec2 Ub{wP*P.u+wN*N.u,wP*P.v+wN*N.v};double dUf=wP*P.dU+wN*N.dU,dVf=wP*P.dV+wN*N.dV;Vec2 gb=wP*gp[P.id]+wN*gp[N.id];Vec2 d=N.centre-P.centre;double ds=dot(d,f.S);Vec2 direct=((N.p-P.p)/ds)*f.S;Vec2 Uf{Ub.x+dUf*(gb.x-direct.x),Ub.y+dVf*(gb.y-direct.y)};F[f.id]=rho*dot(Uf,f.S);if(!finiteNumber(F[f.id]))throw std::runtime_error("Rhie-Chow NaN");}return F;}
vector<double> pressureCoeff(const Mesh&m,double rho){vector<double>c(m.faces.size(),0.0);for(const Face&f:m.faces)if(f.type==BoundaryType::INTERIOR){const Cell&P=m.cells[f.owner],&N=m.cells[f.neighbour];double wP=ownerWeight(m,f),wN=1-wP,dUf=wP*P.dU+wN*N.dU,dVf=wP*P.dV+wN*N.dV;Vec2 d=N.centre-P.centre;double den=dot(d,f.S);double q=rho*(dUf*f.S.x*f.S.x+dVf*f.S.y*f.S.y)/den;if(q<=0||!finiteNumber(q))throw std::runtime_error("Bad p coeff");c[f.id]=q;}return c;}
void massResidual(const Mesh&m,const vector<double>&F,vector<double>&r,double&mx,double&tot){r.assign(m.cells.size(),0.0);for(const Face&f:m.faces){r[f.owner]+=F[f.id];if(f.neighbour>=0)r[f.neighbour]-=F[f.id];}mx=tot=0;for(double x:r){if(!finiteNumber(x))throw std::runtime_error("Mass NaN");mx=std::max(mx,std::abs(x));tot+=std::abs(x);}}
int solvePressureCorrection(const Mesh&m,const vector<double>&F,const vector<double>&coef,vector<double>&pp,double tol,int maxIt,double sor,double&last){vector<double>r;double a,b;massResidual(m,F,r,a,b);pp.assign(m.cells.size(),0.0);int ref=cellID(0,m.Nr-1,m.Nr);for(int it=1;it<=maxIt;++it){double mc=0;for(const Cell&P:m.cells){if(P.id==ref){pp[P.id]=0;continue;}double ap=0,rhs=-r[P.id];for(int fid:P.faceIDs){const Face&f=m.faces[fid];if(f.type!=BoundaryType::INTERIOR)continue;int N=otherCell(f,P.id);double an=coef[fid];ap+=an;rhs+=an*pp[N];}double gs=rhs/ap,old=pp[P.id];pp[P.id]=old+sor*(gs-old);mc=std::max(mc,std::abs(pp[P.id]-old));if(!finiteNumber(pp[P.id]))throw std::runtime_error("p' diverged");}last=mc;if(mc<tol)return it;}return maxIt;}
vector<Vec2> pressureGradientField(const Mesh&m,const vector<double>&p){vector<double>dummy(m.faces.size(),0.0);vector<Vec2>g(m.cells.size(),{0,0});for(const Cell&P:m.cells){Vec2 sum{0,0};for(int fid:P.faceIDs){const Face&f=m.faces[fid];Vec2 S=localS(f,P.id);double pf=p[P.id];if(f.type==BoundaryType::INTERIOR){int N=otherCell(f,P.id);pf=faceInterp(m,f,P.id,p[P.id],p[N]);}sum=sum+pf*S;}g[P.id]=sum/P.area;}return g;}
void correctFields(Mesh&m,vector<double>&F,const vector<double>&coef,const vector<double>&pp,double alphaP){auto g=pressureGradientField(m,pp);for(Cell&P:m.cells){P.p+=alphaP*pp[P.id];P.u-=P.dU*g[P.id].x;P.v-=P.dV*g[P.id].y;if(!finiteNumber(P.u)||!finiteNumber(P.v)||!finiteNumber(P.p))throw std::runtime_error("Correction diverged");}for(const Face&f:m.faces){if(f.type==BoundaryType::INTERIOR)F[f.id]+=coef[f.id]*(pp[f.owner]-pp[f.neighbour]);else if(f.type==BoundaryType::WALL)F[f.id]=0.0;}}
void normalizePressure(Mesh&m){double s=0;int n=0;for(const Cell&c:m.cells)if(c.j==m.Nr-1){s+=c.p;++n;}double mean=s/n;for(Cell&c:m.cells)c.p-=mean;}

void turbulenceSweepsFn(Mesh&m,const vector<double>&massFlux,double rho,double mu,double Uinf,double Vinf,double kInf,double wInf,double mutInf,double alphaK,double alphaW,int sweeps,double mutMaxRatio,double secondOrderBlend,double&maxRelK,double&maxRelW){
    const double betaStar=0.09,sigmaW2=0.856;double nu=mu/rho;vector<double>zero(m.faces.size(),0.0),wWall=omegaWallValues(m,nu);maxRelK=maxRelW=0;
    for(int sw=0;sw<sweeps;++sw){
        updateSST(m,rho,mu,Uinf,Vinf,kInf,wInf,mutMaxRatio);
        vector<double>k(m.cells.size()),gammaK(m.cells.size());for(const Cell&c:m.cells){k[c.id]=c.k;gammaK[c.id]=mu+c.sigmaK*c.mut;}auto gk=scalarGradient(m,k,zero,kInf);
        for(Cell&P:m.cells){
            double aP0=betaStar*rho*std::max(P.omega,1e-10)*P.area,nb=0,src=P.Pk*P.area;
            for(int fid:P.faceIDs){
                const Face&f=m.faces[fid];double F=(f.owner==P.id)?massFlux[fid]:-massFlux[fid];double gf=gammaFace(m,f,P.id,gammaK,mu,mu+P.sigmaK*mutInf);double D=conductance(m,f,P.id,gf);
                Vec2 E,T,d;faceDecomp(m,f,P.id,E,T,d);src+=gf*dot(faceGrad(m,f,P.id,k,gk,zero,kInf),T);
                if(f.type==BoundaryType::INTERIOR){
                    int N=otherCell(f,P.id);double aN=D+std::max(-F,0.0);aP0+=D+std::max(F,0.0);nb+=aN*m.cells[N].k;
                    double phiUp=(F>=0.0)?k[P.id]:k[N];
                    double phiHO=limitedLinearUpwindFaceValue(m,f,P.id,F,k,gk);
                    src-=secondOrderBlend*F*(phiHO-phiUp);
                }else if(f.type==BoundaryType::WALL){aP0+=D;}
                else{aP0+=D+std::max(F,0.0);src+=(D+std::max(-F,0.0))*kInf;}
            }
            double old=P.k,aP=aP0/alphaK,newv=(nb+src+(1-alphaK)/alphaK*aP0*old)/aP;newv=std::clamp(newv,1e-14,100.0);
            maxRelK=std::max(maxRelK,std::abs(newv-old)/(std::abs(newv)+kInf+1e-14));P.k=newv;
        }

        updateSST(m,rho,mu,Uinf,Vinf,kInf,wInf,mutMaxRatio);for(const Cell&c:m.cells)k[c.id]=c.k;gk=scalarGradient(m,k,zero,kInf);
        vector<double>w(m.cells.size()),gammaW(m.cells.size());for(const Cell&c:m.cells){w[c.id]=c.omega;gammaW[c.id]=mu+c.sigmaW*c.mut;}auto gw=scalarGradient(m,w,wWall,wInf);
        for(Cell&P:m.cells){
            double aP0=P.beta*rho*std::max(P.omega,1e-10)*P.area,nb=0;
            double crossSrc=2.0*(1.0-P.F1)*rho*sigmaW2/std::max(P.omega,1e-10)*dot(gk[P.id],gw[P.id]);double src=(P.gamma*rho*P.S2+crossSrc)*P.area;
            for(int fid:P.faceIDs){
                const Face&f=m.faces[fid];double F=(f.owner==P.id)?massFlux[fid]:-massFlux[fid];double gf=gammaFace(m,f,P.id,gammaW,mu,mu+P.sigmaW*mutInf);double D=conductance(m,f,P.id,gf);
                Vec2 E,T,d;faceDecomp(m,f,P.id,E,T,d);src+=gf*dot(faceGrad(m,f,P.id,w,gw,wWall,wInf),T);
                if(f.type==BoundaryType::INTERIOR){
                    int N=otherCell(f,P.id);double aN=D+std::max(-F,0.0);aP0+=D+std::max(F,0.0);nb+=aN*m.cells[N].omega;
                    double phiUp=(F>=0.0)?w[P.id]:w[N];
                    double phiHO=limitedLinearUpwindFaceValue(m,f,P.id,F,w,gw);
                    src-=secondOrderBlend*F*(phiHO-phiUp);
                }else if(f.type==BoundaryType::WALL){aP0+=D;src+=D*wWall[f.id];}
                else{aP0+=D+std::max(F,0.0);src+=(D+std::max(-F,0.0))*wInf;}
            }
            double old=P.omega,aP=aP0/alphaW,newv=(nb+src+(1-alphaW)/alphaW*aP0*old)/aP;newv=std::clamp(newv,1e-10,1e12);
            maxRelW=std::max(maxRelW,std::abs(newv-old)/(std::abs(newv)+wInf+1e-10));P.omega=newv;
        }
    }
    updateSST(m,rho,mu,Uinf,Vinf,kInf,wInf,mutMaxRatio);
}

void calculateForcesAndYPlus(const Mesh&m,double rho,double mu,double speedInf,double Uinf,double Vinf,double alpha,double chord,double&ClP,double&CdP,double&ClV,double&CdV,double&minYp,double&maxYp,double&meanYp){
    vector<double>u(m.cells.size()),v(m.cells.size()),zero(m.faces.size(),0.0);for(const Cell&c:m.cells){u[c.id]=c.u;v[c.id]=c.v;}auto gu=scalarGradient(m,u,zero,Uinf),gv=scalarGradient(m,v,zero,Vinf);Vec2 Fp{0,0},Fv{0,0};double q=0.5*rho*speedInf*speedInf,nu=mu/rho;minYp=std::numeric_limits<double>::max();maxYp=meanYp=0;int nwall=0;std::ofstream out("naca_sst_second_order_wall.csv");out<<"face_id,x,y,p,cp,tau_t,yplus\n"<<std::setprecision(15);
    for(const Face&f:m.faces)if(f.type==BoundaryType::WALL){const Cell&P=m.cells[f.owner];Vec2 d=f.centre-P.centre;Vec2 guw=correctedBoundaryGradient(gu[P.id],d,P.u,0.0),gvw=correctedBoundaryGradient(gv[P.id],d,P.v,0.0);double txx=2*mu*guw.x,txy=mu*(guw.y+gvw.x),tyy=2*mu*gvw.y;Vec2 n=f.S/f.length;Vec2 tractionFluid{txx*n.x+txy*n.y,txy*n.x+tyy*n.y};Vec2 bodyVisc=-f.length*tractionFluid;Fv=Fv+bodyVisc;Fp=Fp+P.p*f.S;Vec2 tangent={-n.y,n.x};double tauT=dot(-tractionFluid,tangent);double utau=std::sqrt(std::abs(tauT)/rho);double yp=utau*P.wallDistance/nu;minYp=std::min(minYp,yp);maxYp=std::max(maxYp,yp);meanYp+=yp;++nwall;out<<f.id<<","<<f.centre.x<<","<<f.centre.y<<","<<P.p<<","<<P.p/q<<","<<tauT<<","<<yp<<"\n";}
    meanYp/=std::max(nwall,1);Vec2 drag{std::cos(alpha),std::sin(alpha)},lift{-std::sin(alpha),std::cos(alpha)};CdP=dot(Fp,drag)/(q*chord);ClP=dot(Fp,lift)/(q*chord);CdV=dot(Fv,drag)/(q*chord);ClV=dot(Fv,lift)/(q*chord);
}

double maxMutRatio(const Mesh&m,double mu){double r=0;for(const Cell&c:m.cells)r=std::max(r,c.mut/mu);return r;}

int main(){
    try{
        const string meshFile="ogrid_highRe.csv";
        const string restartFile="naca_sst_first_order_solution.csv";
        const double rho=1.0,chord=1.0,speedInf=1.0,Re=6.0e6,mu=rho*speedInf*chord/Re;
        const double alphaDeg=10.0,pi=std::acos(-1.0),alpha=alphaDeg*pi/180.0,Uinf=speedInf*std::cos(alpha),Vinf=speedInf*std::sin(alpha);
        const double TI=0.001,mutRatioInf=10.0,kInf=1.5*std::pow(TI*speedInf,2),mutInf=mutRatioInf*mu,wInf=rho*kInf/mutInf;

        // Conservative relaxation because the second-order terms are applied
        // explicitly as deferred corrections.
        const double alphaMom=0.25,alphaP=0.15,alphaK=0.30,alphaW=0.25,mutMaxRatio=1.0e5;
        const int momSweeps=2,turbSweeps=2,maxOuter=15000,secondOrderRamp=1000;
        const double massTol=1e-7,velTol=1e-7,turbTol=1e-5,pTol=1e-6;

        Mesh mesh=buildMesh(meshFile,Uinf,Vinf,kInf,wInf,mutInf);
        bool restarted=loadRestart(mesh,restartFile);
        if(restarted) normalizePressure(mesh);
        updateSST(mesh,rho,mu,Uinf,Vinf,kInf,wInf,mutMaxRatio);
        vector<double>F=restarted?restartFluxFromVelocity(mesh,rho,Uinf,Vinf):initialFlux(mesh,rho,Uinf,Vinf),pp;
        bool converged=false;int finalIt=0;double maxMass=1e30,totalMass=1e30,dVel=1e30,dK=1e30,dW=1e30,maxPP=1e30,finalBlend=0.0;

        std::cout<<"\nNACA 0012 k-omega SST - SECOND-ORDER CONVECTION\n============================================\n";
        std::cout<<"Cells: "<<mesh.cells.size()<<"\nRe: "<<Re<<"\nalpha: "<<alphaDeg<<" deg\nmu: "<<mu<<"\nk_inf: "<<kInf<<"\nomega_inf: "<<wInf<<"\n";
        std::cout<<"Restart: "<<(restarted?"LOADED first-order solution":"NOT FOUND - freestream start")<<"\n";
        std::cout<<"Scheme: limited linear upwind + deferred correction\n\n";

        for(int it=1;it<=maxOuter;++it){
            finalIt=it;
            // Ramp from first-order to full second-order to avoid shocking the
            // already-converged RANS solution.
            finalBlend=std::min(1.0,0.10+0.90*static_cast<double>(it)/static_cast<double>(secondOrderRamp));
            vector<double>ou(mesh.cells.size()),ov(mesh.cells.size());for(const Cell&c:mesh.cells){ou[c.id]=c.u;ov[c.id]=c.v;}
            momentumSweepsFn(mesh,F,rho,mu,Uinf,Vinf,mutInf,alphaMom,momSweeps,finalBlend);
            vector<double>Fp=rhieChow(mesh,rho,Uinf,Vinf);auto pc=pressureCoeff(mesh,rho);double psolver=0;
            solvePressureCorrection(mesh,Fp,pc,pp,1e-8,250,1.6,psolver);correctFields(mesh,Fp,pc,pp,alphaP);normalizePressure(mesh);F=Fp;
            turbulenceSweepsFn(mesh,F,rho,mu,Uinf,Vinf,kInf,wInf,mutInf,alphaK,alphaW,turbSweeps,mutMaxRatio,finalBlend,dK,dW);
            vector<double>r;massResidual(mesh,F,r,maxMass,totalMass);dVel=0;for(const Cell&c:mesh.cells)dVel=std::max(dVel,std::hypot(c.u-ou[c.id],c.v-ov[c.id]));
            maxPP=0;for(double x:pp)maxPP=std::max(maxPP,std::abs(x));
            if(!finiteNumber(maxMass)||!finiteNumber(dVel)||!finiteNumber(dK)||!finiteNumber(dW))throw std::runtime_error("Second-order SST outer iteration diverged");
            if(it==1||it%100==0)std::cout<<"Iter "<<it<<"  blend "<<finalBlend<<"  mass "<<maxMass<<"  dU "<<dVel<<"  dk(rel) "<<dK<<"  dw(rel) "<<dW<<"  mut/mu max "<<maxMutRatio(mesh,mu)<<"\n";
            // Only accept convergence once the full second-order scheme is active.
            if(finalBlend>=0.999999&&maxMass<massTol&&dVel<velTol&&dK<turbTol&&dW<turbTol&&maxPP<pTol){converged=true;break;}
        }

        vector<double>r;massResidual(mesh,F,r,maxMass,totalMass);double ClP,CdP,ClV,CdV,minY,maxY,meanY;
        calculateForcesAndYPlus(mesh,rho,mu,speedInf,Uinf,Vinf,alpha,chord,ClP,CdP,ClV,CdV,minY,maxY,meanY);
        double minU=1e300,maxU=-1e300,minV=1e300,maxV=-1e300,minS=1e300,maxS=-1e300,minP=1e300,maxP=-1e300,minK=1e300,maxK=-1e300,minW=1e300,maxW=-1e300;
        for(const Cell&c:mesh.cells){double s=std::hypot(c.u,c.v);minU=std::min(minU,c.u);maxU=std::max(maxU,c.u);minV=std::min(minV,c.v);maxV=std::max(maxV,c.v);minS=std::min(minS,s);maxS=std::max(maxS,s);minP=std::min(minP,c.p);maxP=std::max(maxP,c.p);minK=std::min(minK,c.k);maxK=std::max(maxK,c.k);minW=std::min(minW,c.omega);maxW=std::max(maxW,c.omega);}

        std::ofstream sol("naca_sst_second_order_solution.csv");
        sol<<"cell_id,i,j,x,y,area,wall_distance,u,v,p,speed,k,omega,mut,mut_over_mu,F1,F2,mass_residual\n"<<std::setprecision(15);
        for(const Cell&c:mesh.cells)sol<<c.id<<","<<c.i<<","<<c.j<<","<<c.centre.x<<","<<c.centre.y<<","<<c.area<<","<<c.wallDistance<<","<<c.u<<","<<c.v<<","<<c.p<<","<<std::hypot(c.u,c.v)<<","<<c.k<<","<<c.omega<<","<<c.mut<<","<<c.mut/mu<<","<<c.F1<<","<<c.F2<<","<<r[c.id]<<"\n";

        std::cout<<"\n============================================\nSECOND-ORDER SST RESULT\n============================================\n";
        std::cout<<"STATUS: "<<(converged?"CONVERGED":"MAX ITERATIONS")<<"\nFinal outer iteration: "<<finalIt<<"\nFinal second-order blend: "<<finalBlend;
        std::cout<<"\nMaximum mass residual: "<<maxMass<<"\nTotal absolute mass residual: "<<totalMass<<"\nMaximum velocity change: "<<dVel<<"\nMaximum relative k change: "<<dK<<"\nMaximum relative omega change: "<<dW<<"\nMaximum pressure correction: "<<maxPP<<"\nMaximum mut/mu: "<<maxMutRatio(mesh,mu)<<"\n\n";
        std::cout<<"u range: "<<minU<<" to "<<maxU<<"\nv range: "<<minV<<" to "<<maxV<<"\nspeed range: "<<minS<<" to "<<maxS<<"\npressure range: "<<minP<<" to "<<maxP<<"\nk range: "<<minK<<" to "<<maxK<<"\nomega range: "<<minW<<" to "<<maxW<<"\n\n";
        std::cout<<"AERODYNAMIC COEFFICIENTS\nCl_p = "<<ClP<<"\nCd_p = "<<CdP<<"\nCl_v = "<<ClV<<"\nCd_v = "<<CdV<<"\nCl = "<<ClP+ClV<<"\nCd = "<<CdP+CdV;
        std::cout<<"\n\nACTUAL WALL y+\nmin y+ = "<<minY<<"\nmean y+ = "<<meanY<<"\nmax y+ = "<<maxY;
        std::cout<<"\n\nGenerated:\n  naca_sst_second_order_solution.csv\n  naca_sst_second_order_wall.csv\n============================================\n";
        return 0;
    }catch(const std::exception&e){std::cerr<<"\nERROR: "<<e.what()<<"\n";return 1;}
}

