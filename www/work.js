document.addEventListener("DOMContentLoaded",function(){
 const q=id=>document.getElementById(id);
 function mark(page){
  document.querySelectorAll(".navitem").forEach(b=>{
   if(b.dataset.page===page){b.setAttribute("aria-current","page");b.scrollIntoView({block:"nearest"});}
   else b.removeAttribute("aria-current");
  });
 }
 mark("home");
 const step=e=>e.target.closest("button[data-step]");
 document.addEventListener("click",e=>{
  const item=step(e);
  if(item)q("step_select").selectize.setValue(item.dataset.step);
 });
 document.addEventListener("dragstart",e=>{
  const item=step(e);
  if(item)e.dataTransfer.setData("text/plain",item.dataset.step);
 });
 document.addEventListener("dragover",e=>{
  const item=step(e);
  if(item){e.preventDefault();item.classList.add("drop");}
 });
 document.addEventListener("dragleave",e=>step(e)?.classList.remove("drop"));
 document.addEventListener("drop",e=>{
  const item=step(e);
  if(!item)return;
  e.preventDefault();
  item.classList.remove("drop");
  const source=e.dataTransfer.getData("text/plain");
  Shiny.setInputValue("drag_step",{source,target:item.dataset.step},{priority:"event"});
 });
 document.addEventListener("click",e=>{
  const b=e.target.closest("[data-page]");
  if(!b)return;
  Shiny.setInputValue("nav",b.dataset.page,{priority:"event"});
  document.body.classList.remove("showmenu");
  window.scrollTo(0,0);
 });
 $(document).on("shiny:inputchanged",e=>{if(e.name==="page")mark(e.value)});
 q("menu").onclick=()=>document.body.classList.toggle("showmenu");
 q("theme").onclick=()=>{
  const dark=document.documentElement.getAttribute("data-bs-theme")!=="dark";
  document.documentElement.setAttribute("data-bs-theme",dark?"dark":"light");
  q("theme").textContent=dark?"Light mode":"Dark mode";
 };
 document.addEventListener("keydown",e=>{if(e.key==="Escape")document.body.classList.remove("showmenu")});
});
