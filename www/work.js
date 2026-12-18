document.addEventListener("DOMContentLoaded",function(){
 const q=id=>document.getElementById(id);
 function mark(page){
  document.querySelectorAll(".navitem").forEach(b=>{
   if(b.dataset.page===page)b.setAttribute("aria-current","page");
   else b.removeAttribute("aria-current");
  });
 }
 mark("home");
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
