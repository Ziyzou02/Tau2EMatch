# Review-only independent unaveraged radial checks; source paths remain project-relative.
include("quadrature.jl")
module OriginalRadial
include(joinpath(@__DIR__, "..", "finite13_stable.jl"))
end
setprecision(BigFloat, BITS)
function direct_symmetric(f)
    h=one(FT)/80
    ans=zero(FT)
    for n in 0:10000
        t=h*n
        zz=PIVAL*sinh(t)
        zz > BITS*log(FT(2))+64 && break
        ee=exp(-zz)
        u=ee/(1+ee)
        ans += (n == 0 ? one(FT)/2 : one(FT))*PIVAL*cosh(t)*ee/(1+ee)^2*f(u)
    end
    2h*ans
end
rows=Dict[]
for text in ("0.00000001", "0.1", "0.249", "0.25", "0.251", "1", "10", "100000000")
    q=parse(FT,text)
    got=moments4(q)
    for j in 1:4
        direct=direct_symmetric(u->OriginalRadial.radial4_13(u*(1-u)/q)[j]/q^(j-1))
        err=abs(got[j]-direct)/max(one(FT),abs(got[j]),abs(direct))
        relative=abs(got[j]-direct)/max(abs(got[j]),abs(direct))
        push!(rows,Dict("kind"=>"independent_moment4", "q"=>text,"moment"=>j,"scaled_error"=>string(err),"relative_error"=>string(relative)))
    end
end
record=Dict("all_passed"=>all(parse(BigFloat,r["scaled_error"])<big"1e-30" && parse(BigFloat,r["relative_error"])<big"1e-25" for r in rows),
  "bits"=>BITS,"checks"=>rows,"scope"=>"New direct parameter quadrature of original radial4_13, including q=1/4 and small/large q; no full matching-integral convergence claim",
  )
open(joinpath(SFOUT,"independent_moment4_review.toml"),"w") do io
 TOML.print(io,record;sorted=true)
end
println("Independent moment4 checks=",record["all_passed"],"; max scaled error=",maximum(parse(BigFloat,r["scaled_error"]) for r in rows))
record["all_passed"] || exit(2)
