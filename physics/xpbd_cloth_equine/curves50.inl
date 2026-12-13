// Include after staging.hpp in city.cpp. A separate direct query takes the
// exact same pose path as horse(), including the support raster adjustment.
extern "C" void curves50(double t,const double*d,int*counts,void**out){
 static thread_local fifty::Stream s;
 s.points.clear();s.radii.clear();s.starts.clear();s.colors.clear();
 Mesh m;
 struct Scope{Scope(fifty::Stream& s){fifty::collect=&s;}~Scope(){fifty::collect=nullptr;}} scope(s);
 for(int j=0;j<2;j++){
  double f=smooth((4.-t)/1.6)+smooth((t-10.)/1.6);
  m.root=Basis{{-40+d[5]-d[6],ground(-108)+.011,-108}}*Basis{{0,-.065*(j-.5)*1.12,(j-.5)*1.12}};
  horse(m,horsePath(t,d[5],f,j,-.065),j,nullptr);
 }
 for(int j:{2,3}){
  bool river=j==2;
  m.root=river?yaw(atan2(-.6,.8),{d[0],d[1],d[2]}):Basis{{33,ground(-62)+.012,-62}};
  Path path{t,river?d[3]:0,river?d[4]:0,{}};
  for(int i=0;i<4;i++){
   const double*a=d+7+3*i;
   path.hoof[i]=river?V{a[0],a[1],a[2]}:V{(i<2?.65:-.68)+.095*sin(i*4.),-.15*(i%2?.18:-.18),i%2?.18:-.18};
  }
  horse(m,path,j,nullptr);
 }
 fourth::Passage run(t);m.root=run.frame();
 horse(m,horsePath(t,run.d,run.speed,0,-.15),3,nullptr);
 counts[0]=s.points.size();counts[1]=s.starts.size();
 out[0]=s.points.data();out[1]=s.radii.data();out[2]=s.starts.data();out[3]=s.colors.data();
}
