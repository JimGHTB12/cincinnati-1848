#pragma once
Buffer rare48;Tex moments48;
extern "C" void materialModes(int mode,int glass){
 Scene &s=frameScene;
 s.returnMode=mode;s.guideGlass=glass;
 if(mode==2&&!moments48.id){
    std::ifstream stream("walk.raw",std::ios::binary);
    std::vector<float4> table(33*131);
    if(!stream.read((char*)table.data(),table.size()*16) || stream.peek()!=std::char_traits<char>::eof()){
        fprintf(stderr,"Wrong Smith transfer table size\n");abort();
    }
    moments48.init<float4>(131,33,0,false);
    CU(cudaMemcpy2DToArray(moments48.a,0,0,table.data(),131*16,131*16,33,cudaMemcpyHostToDevice));
    s.walkTable=moments48.id;
 }
}
void capturePulses(Scene& s){
 s.events=nullptr;
 if(!std::getenv("CINE_GLINT_REPORT"))return;
 rare48.reserve(sizeof(EventReport));
 s.events=(EventReport*)rare48.d;
 CU(cudaMemset(s.events,0,sizeof(U)));
}
void dumpPulses(const Scene& s,int frame){
 if(!s.events)return;
 EventReport report{};
 CU(cudaMemcpy(&report,s.events,sizeof(report),cudaMemcpyDeviceToHost));
 FILE *store=fopen(std::getenv("CINE_GLINT_REPORT"),"a");
 if(!store){perror("event report");abort();}
 fprintf(store,"# f=%d shutter_offset=%d return=%d guided=%d count=%u\n",frame,s.offset,s.returnMode,s.guideGlass,report.count);
 for(U i=0;i<min(maxPulses,report.count);i++){
   auto a=report.rows[i];
   fprintf(store,"%d,%u,%u,%u,%u,%u,%u,%u,%.6g,%.8g,%.8g,%.8g,%.8g,%.8g,%.8g\n",
    frame,a.pixel%s.w,a.pixel/s.w,a.sample,a.primary,a.kind,a.bounce,a.event,a.rough,
    a.p.x,a.p.y,a.p.z,a.signal.x,a.signal.y,a.signal.z);
 }
 fclose(store);
}
