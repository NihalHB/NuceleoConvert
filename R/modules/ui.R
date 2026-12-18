PAGES <- c(home="Overview",manage="Sequence Manager",convert="Conversion Toolkit",qc="RNA Quality Control",
           composition="Sequence Composition",orfs="ORF and Translation",codons="Codon Usage",
           features="RNA Features",assembly="Transcriptome Analysis",compare="Comparative Analysis",
           export="Reports and Export",guide="Documentation")
ICONS <- c("table-cells-large","folder-open","right-left","clipboard-check","chart-column","bars-staggered",
           "table-cells","magnifying-glass","layer-group","code-compare","file-arrow-down","book-open")
ICONS <- setNames(ICONS,names(PAGES))
PAGES <- c(PAGES,passport="Transcript passport",atlas="Transcriptome atlas",matrix="Evidence matrix",
           lab="Filtering lab",annotations="Functional annotation",audit="Consistency checks",
           structure="RNA structure",studio="Figure composer",workflow="Workflow designer",assemblies="Assembly comparison")
ICONS <- c(ICONS,passport="id-card",atlas="braille",matrix="table",lab="sliders",annotations="tags",audit="list-check",
           structure="bezier-curve",studio="palette",workflow="diagram-project",assemblies="chart-line")
groups <- list(Workspace=c("home","manage","workflow"),Exploration=c("atlas","passport","matrix","annotations","audit"),
               Sequences=c("convert","qc","composition","orfs","codons","features","structure"),
               Assemblies=c("assembly","lab","assemblies","compare"),Publication=c("studio","export","guide"))
panel <- function(title,...,class="") div(class=paste("sheet",class),h3(title),...)
fields <- function(...) div(class="fields",...)
two <- function(...) div(class="two",...)
hint <- function(...) div(class="hint",...)
go <- function(id,label) actionButton(id,label,class="btn-primary")
num <- function(id,label,x,min=0,max=1e9) numericInput(id,label,x,min,max)
view_ui <- function(id) {
  ns <- NS(id)
  conditionalPanel("output.hasresults",ns=ns,div(class="sheet",div(class="viewbar",selectInput(ns("table"),"Result table",NULL),
      downloadButton(ns("csv"),"CSV"),downloadButton(ns("tsv"),"TSV")),
      DT::DTOutput(ns("rows")),uiOutput(ns("hidden_note")),
      conditionalPanel("output.hasplots",ns=ns,
        div(class="viewbar plotbar",selectInput(ns("plot"),"Figure",NULL),
            selectInput(ns("format"),"Format",c("PNG"="png","PDF"="pdf",if(requireNamespace("svglite",quietly=TRUE))c("SVG"="svg"))),
            conditionalPanel("input.format=='png'",ns=ns,numericInput(ns("dpi"),"DPI",300,72,600,step=1)),
            downloadButton(ns("figure"),"Figure"),downloadButton(ns("data"),"Plot CSV")),
        plotOutput(ns("image"),height="360px",click=ns("click"),hover=hoverOpts(ns("hover"),delay=90)),
        textOutput(ns("tooltip")))))
}
# Shared controls stay visible above the relevant tab. Jobs snapshot settings on submission.
settings_ui <- function(){
  tagList(
    conditionalPanel("['orfs','compare','assembly'].includes(input.page) || (input.page=='convert' && input.operation=='Translate') || (input.page=='codons' && input.region!='Selected ORF')",
      tags$details(open=NA,class="sheet opts",tags$summary("Genetic code and reading frames"),
        fields(selectInput("code","Genetic code",CODES),
               conditionalPanel("input.page=='convert' || (input.page=='codons' && input.region=='Exploratory frame')",selectInput("frame","Exploratory frame",1:3)),
               conditionalPanel("['orfs','assembly','compare'].includes(input.page)",textInput("starts","Start codons","AUG")),
               conditionalPanel("['orfs','assembly','compare'].includes(input.page)",num("minaa","Minimum peptide (aa)",10,1))),
        conditionalPanel("['orfs','assembly','compare'].includes(input.page)",
          fields(checkboxInput("both","Also scan reverse complement"),checkboxInput("partial","Include starts without a terminal stop"))))),
    conditionalPanel("['qc','composition','features','compare','assembly'].includes(input.page)",
      div(class="sheet options",fields(
        conditionalPanel("['qc','composition','features'].includes(input.page)",num("width","Window (symbols)",30,1)),
        conditionalPanel("['qc','composition','features'].includes(input.page)",num("step","Step",5,1)),
        conditionalPanel("['composition','compare'].includes(input.page)",num("k","Word length k",3,1,6)),
        conditionalPanel("input.page!='qc'",textInput("motif","Motif","AAUAAA")),
        conditionalPanel("input.page!='qc'",checkboxInput("iupac","Expand IUPAC in motif",TRUE))))))
}
work_ui <- function(){
  pages <- list(
    home=uiOutput("overview"),
    manage=tagList(
      two(panel("Add a dataset",textInput("setname","Dataset name",placeholder="Defaults to filename or Paste"),
            radioButtons("source","Source",c("Paste"="paste","File"="file"),inline=TRUE),
            conditionalPanel("input.source=='paste'",textAreaInput("paste","Raw sequence or FASTA",rows=5,placeholder=">transcript_01\nAUGCCU…")),
            conditionalPanel("input.source=='file'",fileInput("file","FASTA, text or gzip"),hint("Up to 300 MiB expanded per file.")),
            textInput("metadata","Description (optional)"),go("load","Add dataset"),actionButton("demo2","Add example B")),
          panel("Preprocessing",selectInput("type","Input and orientation",TYPES),
            hint("Automatic uses the supplied direction as 5′ to 3′ and converts T to U. A, C and G alone cannot distinguish DNA from RNA. Mixed T/U needs Generic."),
            checkboxGroupInput("clean","Remove only the selected symbols",c("Gaps (– or .)"="gaps","Invalid characters"="invalid","N only"="N","All IUPAC ambiguities"="ambiguity")),
            hint("Whitespace is formatting. Removing symbols can create new motifs, join codons and shift coordinates. Original records are retained."),
            actionButton("demo","Add example A"))),
      uiOutput("preview"),uiOutput("inventory")),
    convert=tagList(panel("Transform the processed sequence",
      fields(selectInput("operation","Operation",c("RNA","DNA","Reverse","Complement","DNA complement","RNA reverse complement","DNA reverse complement","Trim","Extract","Trim terminal A","Translate")),
             checkboxInput("batch","Whole dataset")),
      conditionalPanel("input.operation=='Trim'",fields(num("left","Remove from left",0),num("right","Remove from right",0))),
      conditionalPanel("input.operation=='Extract'",fields(num("first","First position",1,1),num("last","Last position",30,1))),
      conditionalPanel("input.operation=='Trim terminal A'",num("trimA","Minimum tract",8,1),checkboxInput("confirm","I confirm removal of terminal A tracts")),
      hint("RNA and DNA options change alphabets. Select a template orientation during import for transcription. A complement alone runs 3′ to 5′. Translation uses complete triplets and * for stops."),
      go("convert","Convert")),uiOutput("converted_box"),view_ui("convert_view")),
    qc=tagList(panel("Sequence properties",fields(num("run","Minimum run",5,2),num("low","Low entropy below (bits)",1.2,0,2)),
      hint("FASTA describes residues. Phred scores, error rates and RNA integrity require additional evidence."),
      go("qc","Calculate properties")),uiOutput("qc_box"),view_ui("qc_view")),
    composition=tagList(panel("Words and windows",checkboxInput("reverse_motif","Find motifs on both strands"),
      hint("Searches overlap. Ambiguity expansion applies to the pattern only. Position previews show up to 500 symbols."),
      go("composition","Analyze composition")),uiOutput("inspect"),uiOutput("composition_box"),view_ui("composition_view")),
    orfs=tagList(panel("Candidate reading frames",hint("All three frames are scanned. Coverage includes the stop triplet when present. Click a track or select a candidate. ORFs alone do not establish coding status."),
      go("orfs","Find ORFs")),uiOutput("peptide"),uiOutput("orfs_box"),view_ui("orfs_view")),
    codons=tagList(panel("Choose a coding region",
       selectInput("region","Region",c("Exploratory frame","Selected ORF","Current record is a CDS","Dataset of CDSs")),
       hint("CDS inputs start in frame 1. An ORF inherits its scan code. Whole transcript frames may include UTRs. Stop codons are counted separately from amino acids."),
       go("codons","Calculate codon usage")),uiOutput("codons_box"),view_ui("codons_view")),
    features=tagList(panel("Candidate RNA features",fields(num("tail","Minimum terminal A tract",8,1),num("rich","Rich windows ≥ (%)",70,0,100)),
      hint("Screens AAUAAA, AUUAAA, AUUUA and your motif. Select a forward ORF to infer flanking regions and upstream candidates. Missing terminal A does not establish absence of polyadenylation."),
      go("features","Find features")),uiOutput("features_box"),view_ui("features_view")),
    assembly=tagList(panel("Assembly profile",hint("Lengths count IUPAC nucleotides. N50 describes contiguity. Completeness, expression and correctness require independent evidence."),
       go("scan","Scan all records for ORFs and motif")),uiOutput("scan_box"),
       tags$details(class="sheet",tags$summary("Filter transcripts and export FASTA"),
          fields(num("minlen","Minimum nt",0),num("maxlen","Maximum nt",1e9),num("gmin","Minimum GC %",0,0,100),num("gmax","Maximum GC %",100,0,100)),
          fields(num("amb","Max. ambiguity %",100,0,100),num("aa","Minimum longest ORF (aa)",0),num("cov","Minimum max. coverage %",0,0,100),textInput("id","ID contains")),
          checkboxInput("hit","Require motif from the last scan"),go("filter","Apply filters"),uiOutput("filter_note")),
       view_ui("assembly_view")),
    compare=tagList(panel("Compare all loaded datasets",hint("Summaries use processed sequences and forward motif counts. These comparisons do not measure expression."),
       checkboxInput("cds","All datasets contain CDSs in frame 1. Include codon frequencies."),
       checkboxInput("cluster","Average-linkage clustering on standardized k-mer percentages"),
       go("compare","Run comparison")),uiOutput("compare_box"),view_ui("compare_view")),
    export=tagList(panel("Project archive",textInput("project","Project title","RNA sequence analysis"),
       hint("Scripts and archives include original sequences, evidence and metadata. Keep sensitive data local. Session files contain all loaded inputs. PDF export uses local Cairo when available."),
       conditionalPanel("output.ready",div(class="buttons",downloadButton("script","Reproducible R script"),downloadButton("report","HTML report"),if(capabilities("cairo"))downloadButton("pdf","PDF report"),downloadButton("archive","Complete ZIP"),
           downloadButton("config","Configuration"),downloadButton("session","Save session"))),conditionalPanel("!output.ready",hint("Load a dataset to enable exports."))),
       panel("Restore a saved session",hint("Restoring replaces the workspace and reruns saved analyses. Only open your own compatible session files."),
             fileInput("restorefile","Session (.json.gz)"),go("restore","Restore session")),
       panel("Session history",DT::DTOutput("events"))),
    guide=tagList(panel("Using NucleoConvert",tags$pre(class="manual",paste(readLines("docs/GUIDE.md",warn=FALSE),collapse="\n"))),
                  panel("Methods",tags$pre(class="manual",paste(readLines("docs/METHODS.md",warn=FALSE),collapse="\n"))),
                  panel("About",p("Developed by Nihal Habib · UM6SS · Fulbright Scholar at George Washington University"),
                        p("NucleoConvert ",VERSION),verbatimTextOutput("versions"))))
  pages <- c(pages,studio_pages())
  nav <- lapply(names(groups),function(g) tagList(div(class="group",g),
    lapply(groups[[g]],function(key) tags$button(type="button",class="navitem","data-page"=key,
        icon(ICONS[[key]]),PAGES[[key]]))))
  fluidPage(theme=bslib::bs_theme(version=5,primary="#00766f",base_font="system-ui"),
    tags$head(tags$title("NucleoConvert 2.1 — RNA Sequence Intelligence"),tags$link(rel="stylesheet",href="style.css"),
              tags$script(src="work.js"),tags$link(rel="stylesheet",href="studio.css")),
    div(class="shell",tags$aside(id="side",div(class="brand",tags$img(src="mark.svg",alt=""),div(strong("NucleoConvert"),span("RNA Sequence Intelligence"))),
      tags$nav(nav),div(class="foot",span("v2.1 · Local session"),tags$button(id="theme",type="button",icon("moon"),"Dark mode"))),
      tags$main(div(class="top",tags$button(id="menu",type="button","aria-label"="Toggle navigation",icon("bars")),
                    div(class="heading",h1(textOutput("heading",inline=TRUE)),uiOutput("subtitle")),
                    div(class="pick",selectInput("active","Dataset",NULL),selectizeInput("record","Record",NULL))),
        uiOutput("notice"),uiOutput("empty"),
        conditionalPanel("output.ready || ['home','manage','export','guide'].includes(input.page)",
          settings_ui(),do.call(tabsetPanel,c(list(id="page",type="hidden"),
             unname(Map(function(key,body) tabPanelBody(key,body),names(pages),pages))))))))
}
