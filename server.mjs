// No upload directory, database, remote job queue, telemetry or external APIs.
import http from 'node:http';
import {spawn} from 'node:child_process';
import {createHash,timingSafeEqual} from 'node:crypto';
import {fileURLToPath} from 'node:url';
const host=process.env.CFD_ORIGIN||'https://peili999.github.io';
const key=process.env.CFD_KEY||'';
if(!/^https:\/\/[a-z\d-]+\.github\.io$/.test(host)||key.length<20)throw Error('Set CFD_ORIGIN and CFD_KEY (at least 20 characters)');
const hash=v=>createHash('sha256').update(v).digest();
const expected=hash('Bearer '+key);
const file=fileURLToPath(new URL('./solve',import.meta.url));
let busy=false;
const server=http.createServer(async(req,res)=>{
 res.setHeader('Cache-Control','no-store');
 res.setHeader('X-Content-Type-Options','nosniff');
 res.setHeader('Referrer-Policy','no-referrer');
 res.setHeader('Vary','Origin');
 const send=(code,msg)=>{
  if(res.destroyed||res.writableEnded)return;
  res.writeHead(code,{'Content-Type':Buffer.isBuffer(msg)?'application/octet-stream':'text/plain; charset=utf-8'});res.end(msg);
 };
 if(req.headers.origin===host){
  res.setHeader('Access-Control-Allow-Origin',host);
  res.setHeader('Access-Control-Allow-Headers','Content-Type, Authorization');
  res.setHeader('Access-Control-Allow-Methods','POST, GET, OPTIONS');
 }
 if(req.method==='GET'&&req.url==='/health')return send(200,'CFD-CLOUD-7002');
 if(req.headers.origin!==host)return send(403,'來源不符合 CFD_ORIGIN 設定。');
 if(req.url!=='/solve')return send(404,'找不到端點。');
 if(req.method==='OPTIONS')return send(204,'');
 if(req.method!=='POST')return send(405,'請使用 POST。');
 if(!timingSafeEqual(hash(req.headers.authorization||''),expected))return send(401,'服務金鑰不正確。');
 if(!/^application\/octet-stream$/i.test(req.headers['content-type']||''))return send(415,'輸入格式錯誤。');
 const size=Number(req.headers['content-length']);
 if(!Number.isInteger(size)||size>21600032||size<68)return send(413,'模型大小超出限制。');
 if(busy)return send(429,'雲端正在處理其他工作，請稍後再按一次。');
 busy=true;
 let child=null;
 try{
  const input=Buffer.alloc(size);let offset=0;
  for await(const piece of req){
   if(offset+piece.length>size)return send(413,'資料過大。');
   piece.copy(input,offset);offset+=piece.length;
  }
  if(offset!==size||input.readFloatLE(0)!==7001||input.readFloatLE(4)*36+32!==size)return send(400,'模型資料不完整。');
  if(res.destroyed)return;
  await new Promise(resolve=>{
   child=spawn(file,[],{env:{},stdio:['pipe','pipe','pipe'],timeout:95000,killSignal:'SIGKILL'});
   const out=[];let err='',total=0;
   res.once('close',()=>{if(child&&child.exitCode===null)child.kill('SIGKILL')});
   child.stdout.on('data',x=>{total+=x.length;if(total<2000000)out.push(x);else child.kill('SIGKILL')});
   child.stderr.on('data',x=>{if(err.length<300)err+=x.toString()});
   child.stdin.on('error',()=>{});
   child.on('error',()=>{send(503,'雲端求解器尚未就緒。');resolve()});
   child.on('close',(code,signal)=>{
    if(code===0&&total>64&&total<2000000)send(200,Buffer.concat(out));
    else if(code===2&&err)send(422,err.slice(0,300));
    else send(503,signal?'雲端工作中斷或逾時，請先改用快速網格。':'伺服器尚未就緒。');
    resolve();
   });
   child.stdin.end(input);
  });
 }catch{send(400,'傳輸中斷。')}finally{busy=false}
});
server.requestTimeout=90000;server.headersTimeout=15000;
server.listen(Number(process.env.PORT||10000),'0.0.0.0');
