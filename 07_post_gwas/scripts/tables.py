"""07I 综合证据与 S1–S6。按交付口径导出，保留空表、精确文本和可追溯的分表。"""
from decimal import Decimal
import gzip
import math
import re

from openpyxl import Workbook,load_workbook
from openpyxl.cell import WriteOnlyCell
from openpyxl.styles import Alignment,Font,PatternFill
from openpyxl.utils import get_column_letter

from common.post import DELIVERY_FILES
from delivery_audit import PRIMARY
from supplementary import COLUMNS
from report_text import summary

INTEGRATED=DELIVERY_FILES["integrated"]
SUPPLEMENT=DELIVERY_FILES["supplement"]
LIGHT="EFF7F5"
NAVY="18384A"
GREEN="006F64"
NA="NA"
TEXT={"Name","Group","Group_A","Group_B","Subspecies","CHR","VCF_Chrom","Sequence","Unit","Rank_Label",
      "Version","Source","Source_06A","Source_07E","Source_07F","Source_07G","Batch_ID","CS",
      "Panel","Study","Trait_A","Trait_B","Chrom_ID","Label","Value","Run","Description","Fields"}
EXCEL_NUMBER=re.compile(r"^-?(?:0|[1-9][0-9]*)(?:[.][0-9]+)?(?:[eE][+-]?[0-9]+)?$")


def scalar(field,v):
    # ID 和极小 P 保持精确文本，普通数值保留为 Excel 可用的数。
    if not isinstance(v,str) or field in TEXT or field.endswith("_ID") or field.startswith("Source_"):
        return v
    if EXCEL_NUMBER.fullmatch(v):
        n=float(v)
        if math.isfinite(n) and (abs(n)>=1e-307 or Decimal(v)==0):
            return int(v) if v.lstrip("-").isdigit() and len(v)<15 else n
    return v


def cell(sheet,value,i,header=False,first=False):
    if isinstance(value,str) and len(value.encode("utf-16-le"))>65534:
        raise ValueError("Excel 单元格过长，不能静默截断 "+sheet.title)
    c=WriteOnlyCell(sheet,value=value)
    if isinstance(value,str):
        c.data_type="s"  # 材料名称以 = 开头也只作为数据
    if header:
        c.fill=PatternFill("solid",fgColor=GREEN if first else NAVY)
        c.font=Font(name="Calibri",size=11,bold=True,color="FFFFFF")
    else:
        if i%2==0:
            c.fill=PatternFill("solid",fgColor=LIGHT)
        c.font=Font(name="Calibri",size=11,color=GREEN if first else NAVY,bold=first)
        if isinstance(value,float):
            c.number_format="0.00000E+00" if 0<abs(value)<.001 else "0.0#####"
    c.alignment=Alignment(vertical="center",wrap_text=header or sheet.title=="Overview")
    return c


def sheet(book,title,rows,empty_fields):
    keys=list(rows[0]) if rows else empty_fields.split()
    if len(rows)>1048575 or len(keys)>16384:
        raise ValueError("Excel 工作表超过格式容量 "+title)
    sh=book.create_sheet(title)
    sh.freeze_panes="B2"
    sh.sheet_view.showGridLines=False
    sh.sheet_properties.pageSetUpPr.fitToPage=True
    sh.sheet_properties.tabColor=GREEN if title=="Overview" else NAVY
    sh.sheet_format.defaultRowHeight=19
    for i,k in enumerate(keys,1):
        width=max([len(k)+4,*(len(str(r[k]))+3 for r in rows[:80])])
        sh.column_dimensions[get_column_letter(i)].width=(
            (40 if i==1 else 90) if title=="Overview" else min(64,max(16,width)))
    sh.row_dimensions[1].height=34
    sh.append([cell(sh,k,0,True,j==0) for j,k in enumerate(keys)])
    for i,r in enumerate(rows,1):
        if r.keys()!=set(keys):
            raise ValueError("导出列不一致 "+title)
        if title=="Overview":
            sh.row_dimensions[i+1].height=min(380,27+20*(len(str(r["Value"]))//62))
        sh.append([cell(sh,scalar(k,r[k]),i,first=(j==0)) for j,k in enumerate(keys)])
    sh.auto_filter.ref=f"A1:{get_column_letter(len(keys))}{len(rows)+1}"


def split_tables(tables,limit=1048575):
    """预留一行表头；按原记录顺序拆分。超过单元格容量的内容逐段保留，不截断。"""
    if not 1<=limit<=1048575:
        raise ValueError("工作表记录数上限错误")
    parts,layout,long_values=[],[],[]
    def split(title,rows,fields):
        for start in range(0,max(1,len(rows)),limit):
            tail="" if start==0 else "_"+str(1+start//limit)
            name=title[:31-len(tail)]+tail
            data=rows[start:start+limit]
            if len(rows)>limit:
                layout.append(dict(Source_Sheet=title,Part_Name=name,First_Record=start+1,
                                   Last_Record=start+len(data),Rows=len(data)))
            parts.append((name,data,fields))
    for title,rows,fields in tables:
        out=[]
        for i,r in enumerate(rows,1):
            current=r
            for k,v in r.items():
                if not isinstance(v,str) or len(v)<16384 or len(v.encode("utf-16-le"))<=65534:
                    continue
                current=dict(current)
                current[k]=f"Long_Values / {title} / {i} / {k}"
                for j in range(0,len(v),16000):
                    long_values.append(dict(Source_Sheet=title,Record=i,Field=k,Chunk=j//16000+1,Value=v[j:j+16000]))
            out.append(current)
        split(title,out,fields)
    if long_values:
        split("Long_Values",long_values,"")
    if layout:
        # 分表索引独立处理，不能把索引自身重新追加到被迭代的记录中。
        for start in range(0,len(layout),limit):
            name="Sheet_Index"+("_"+str(1+start//limit) if start else "")
            parts.append((name,layout[start:start+limit],""))
    titles=[title.casefold() for title,_,_ in parts]
    if "overview" in titles or len(set(titles))!=len(titles):
        raise ValueError("Excel 分表名称重复")
    return parts


def workbook(path,info,tables):
    cover=[dict(Field=k,Value=str(v)) for k,v in info.items()]
    sheets=[("Overview",cover,"Field Value"),*split_tables(tables)]
    book=Workbook(write_only=True)
    book.properties.creator="Rice GWAS"
    for title,rows,fields in sheets:
        sheet(book,title,rows,fields)
    with path.open("xb") as f:
        book.save(f)
    # 写入后回读每一列和每一个值。NA、前导零和极小 P 不能在 Excel 中变义。
    copy=load_workbook(path,read_only=True,data_only=False)
    try:
        if copy.sheetnames!=[x[0] for x in sheets]:
            raise ValueError("Excel 缺少工作表")
        for title,rows,fields in sheets:
            values=copy[title].values
            names=next(values)
            if list(names)!=(list(rows[0]) if rows else fields.split()):
                raise ValueError("Excel 表头不一致 "+title)
            for r,output in zip(rows,values,strict=True):
                for k,v in zip(names,output,strict=True):
                    expected=scalar(k,r[k])
                    ok=math.isclose(v,expected,rel_tol=2e-14,abs_tol=0) if isinstance(v,(float,int)) and isinstance(
                        expected,(float,int)) else v==expected or v is None and expected==""
                    if not ok:
                        raise ValueError(f"Excel 回读不符 {title} {k} {v!r} {expected!r}")
    finally:
        copy.close()


def header(task,step,alias):
    # 零行时也保留完整表头，便于不同批次使用相同的列名。
    path=task.read(step,alias)
    opener=gzip.open if path.suffix==".gz" else open
    with opener(path,"rt",encoding="utf-8") as f:
        return f.readline().strip()


def workbooks(d):
    sample=[dict(Code=code,Group=name if name is not None else "UNASSIGNED",N=d.labels.count(name),
                 Source=d.group_source) for name,code in d.group_codes.items()]
    included=[dict(Trait_ID=t,Use=d.plan[t]["Use"],Reason=d.plan[t]["Reason"],
                   Status=r["Status"],Batch_ID=r["Batch_ID"]) for t,r in d.coverage.items()
              if r["Batch_ID"]==d.info["Batch_ID"]]
    traits=("Traits",d.trait_rows,"Trait_ID Status")
    genes=("Candidates",d.candidate_depth,header(d.task,"07G","corrected")+" Depth_Audit_Status Depth_Audit_N")
    shared=("Shared_Directions",d.shared,"Trait_A Region_A Trait_B Region_B CHR Overlap_Start Overlap_End Variant_ID ALT In_Overlap Beta_A Beta_B P_A P_B Status_A Status_B Direction")
    freq=("Differentiation",d.frequency,"Trait_ID Region_ID Rep_SNP Group_Source ALT Group_A Group_B Called_A Called_B Freq_A Freq_B Delta_A_minus_B Eligible_Groups Wright_Fst Status")
    ranks=("Top20",d.rankings,"Trait_ID Direction Rank Sample_ID Name Subspecies Rounded_Score Continuous_Score Called_Loci Total_Loci Phenotype")
    hit_fields=" ".join(COLUMNS)
    tabs=[traits,("Batch",included,"Trait_ID Use Status"),
          ("GWAS",d.models,"Trait_ID Step Analysis Status"),
          ("Exploratory",d.exploration,header(d.task,"07B","comparison")),
          ("Primary_Hits",d.primary,PRIMARY),
          ("Primary_No_Window",d.primary_out,PRIMARY),
          ("Primary_Leads",d.primary_leads,header(d.task,"06C","leads")),
          ("Regions",d.regions,header(d.task,"07B","regions")),
          ("Single_Only",d.single_only,d.region_fields),
          ("Windows",d.windows,header(d.task,"07B","windows")),
          ("Lead_Audit",d.model_leads,header(d.task,"07B","hit_qc")),
          ("Comparison_Coverage",d.multi_summary,"Trait_ID Step Model Layer Status Hit_N"),
          ("Supplementary_Hits",d.multi,hit_fields),
          ("Unique_Confirmed",d.unique,hit_fields),
          ("Panel_Limited_Full",d.panel_limited,hit_fields),
          ("BLUPmrMLM_Hits",d.exploratory_hits,hit_fields),
          ("Robustness",d.robust,header(d.task,"07H","tier")),
          ("Leave_One_Out",d.leave,header(d.task,"07H","leave")),
          ("Model_Comparison",d.comparisons,"Trait_ID Layer Step Status"),
          ("LD_Clusters",d.clusters,header(d.task,"07B","clusters")),
          ("InterChr_LD",d.interchr,header(d.task,"07B","interchr")),
          ("BPEA",d.bpea,header(d.task,"06P","intervals") if "06P" in d.task.tables else "Trait_ID Source_Model QTL_ID CHR START END"),
          ("MAGMA",d.magma,"Trait_ID N Tested Status"),
          ("FineMapping",d.fine,header(d.task,"07C","summary")),
          ("Peak_Depth",d.depth,"Trait_ID Region_ID Depth_Status"),
          ("Complete_Cases",d.complete,"Trait_ID Region_ID Status"),
          ("Split_Conditional",d.split,"Trait_ID Region_ID Status"),
          ("Window_QC",d.window_qc,"Trait_ID Region_ID Window_ID Mode Status"),
          genes,("Haplotypes",d.strata,"Trait_ID Region_ID Gene_ID Group N Mean"),
          ("Candidate_Pairs",d.pairs,header(d.task,"07F","pairs")),
          ("Interactions",d.interactions,"Trait_ID Step Strict_Hits BH_Hits Status"),
          ("Groups",sample,"Code Group N"),("Group_Calls",d.called,"Trait_ID Region_ID Group Called_N Status"),
          shared,freq,("Score_Audit",d.checks,"Trait_ID Status CV5_Status"),
          ("Scored_Markers",d.markers,"Trait_ID Region_ID Rep_SNP Status"),
          ("Breeding",d.composite,"Sample_ID Composite_Score"),ranks,
          ("Resources",d.resources,"Resource Status Version Detail")]
    info={**d.info,"Model_Roles":"MODEL = formal. EXPLORATORY = 06N. Only formal settings enter leave-one-out.",
          "Priority":"Tier is a validation priority. It has no calibrated false discovery rate.",
          "Coverage":"LOO_Tested includes available settings without a hit. LOO_With_Hit counts actual hit removals.",
          "Multiplicity":"07G counts selected candidates. Multi-locus hit rows never increase this denominator.",
          "Hit_File":DELIVERY_FILES["supplementary"],"Independent_Validation":"See Independent_Validation_Status. Known gene overlap alone is not validation.",
          "Selection":"Post-selection in the discovery panel. The five-fold assessment reuses the selected loci.",
          "Missing":"NA = unavailable or not estimable. An empty sheet has no qualifying records.",
          "Annotations":summary(d.warnings),"Depth_Audit_Status":summary(d.depth_states),
          "Plan_q":("Incomplete plan. Final q unavailable." if d.info["M_Planned"]==NA
                    else "No estimable contrast in this batch." if not d.info["Estimable"]
                    else "Available for estimable contrasts.")}
    workbook(d.out/INTEGRATED,info,tabs)
    workbook(d.out/SUPPLEMENT,info,[("Table_S1_Traits_QC",*traits[1:]),
            ("Table_S2_Known_Genes",d.known,header(d.task,"07E","all_genes")),
            ("Table_S3_Candidates",*genes[1:]),("Table_S4_Shared_Directions",*shared[1:]),
            ("Table_S5_Differentiation",*freq[1:]),("Table_S6_Top20",*ranks[1:])])


