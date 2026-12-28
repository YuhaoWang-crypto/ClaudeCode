import * as T from 'three'
import {OrbitControls} from 'three/addons/controls/OrbitControls.js'
import {STLLoader} from 'three/addons/loaders/STLLoader.js'
const $=s=>document.querySelector(s), canvas=$('canvas')
const scene=new T.Scene(),camera=new T.OrthographicCamera(-90,90,90,-90,.1,1500)
const renderer=new T.WebGLRenderer({canvas,alpha:true,antialias:true})
renderer.setPixelRatio(Math.min(2,devicePixelRatio))
const orbit=new OrbitControls(camera,canvas);orbit.enablePan=false;orbit.minZoom=.45;orbit.maxZoom=5
const geo=new STLLoader().parse(Uint8Array.from(atob(DATA.stl),c=>c.charCodeAt(0)).buffer)
geo.translate(-65,-8,-16);geo.rotateY(-Math.PI/2);geo.rotateX(-Math.PI/2);geo.translate(0,15,23)
const hook=new T.Mesh(geo,new T.MeshStandardMaterial({color:0xdb622f,roughness:.47}))
const desk=new T.Mesh(new T.BoxGeometry(148,1,98),new T.MeshStandardMaterial({color:0x74aaae,transparent:true,opacity:.35,depthWrite:false}))
scene.add(hook,desk,new T.HemisphereLight(0xfffaf0,0xe3eeff,1.7))
for(let [x,y,z,i] of [[60,50,15,1.65],[-50,35,-50,2.4],[-10,25,80,1]]){
let l=new T.DirectionalLight(0xfff7ed,i);l.position.set(x,y,z);scene.add(l)}
function draw(){renderer.render(scene,camera)}
function fit(){let w=canvas.parentNode.clientWidth,h=canvas.parentNode.clientHeight,r=w/h,d=Math.max(74,78/r)
renderer.setSize(w,h);Object.assign(camera,{left:-d*r,right:d*r,top:d,bottom:-d});camera.updateProjectionMatrix();draw()}
function reset(){camera.position.set(170,70,92);camera.zoom=1;orbit.update();fit()}
window.updateDesk=d=>{desk.scale.y=d;desk.position.set(0,40-d/2,-26);draw()}
$('#reset').onclick=reset;orbit.addEventListener('change',draw)
$('#show').onchange=e=>{desk.visible=e.target.checked;draw()}
new ResizeObserver(fit).observe(canvas.parentNode);reset();window.updateDesk(25)
