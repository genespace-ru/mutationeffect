package ru.biosoft.mutationeffect.calculators;

import java.util.Arrays;
import java.util.Collections;
import java.util.Comparator;
import java.util.List;

import javax.json.Json;
import javax.json.JsonObject;
import javax.json.JsonValue;

import ru.biosoft.mutationeffect.AppContext;
import ru.biosoft.mutationeffect.JSONSerializable;
import ru.biosoft.mutationeffect.Variant;
import ru.biosoft.mutationeffect.VariantAttribute;
import ru.biosoft.mutationeffect.VariantAttributeCalculator;
import ru.biosoft.mutationeffect.calculators.vep.VEPCalculator;
import ru.biosoft.mutationeffect.calculators.vep.VEPResult;
import ru.biosoft.mutationeffect.data.BedFile;
import ru.biosoft.mutationeffect.data.Data;
import ru.biosoft.mutationeffect.data.autopvs1.CuratedRegions;
import ru.biosoft.mutationeffect.data.autopvs1.Domain;
import ru.biosoft.mutationeffect.data.autopvs1.Hotspot;

public class FunctionalRegion extends VariantAttributeCalculator {

	public static final String ATTR_NAME = "AlteredRegionIsFunctional";
	
	//Data
	Domain domain;
	Hotspot hotspot;
	CuratedRegions curatedRegions; 
	
	@Override
	public void init(AppContext context) throws Exception {
		require(VEPCalculator.ATTR_NAME);
		domain = Data.getData(Domain.class, context);
		hotspot = Data.getData(Hotspot.class, context);
		curatedRegions = Data.getData(CuratedRegions.class, context);
	}
	
	@Override
	public void calculate(Variant v, VariantAttributeCalculator.Result r) throws Exception {
		for(VariantAttribute<?> attr : r.variantAttributes)
			if(attr.name.equals(VEPCalculator.ATTR_NAME))
			{
				VEPResult vepResult = (VEPResult) attr.value;
				Result functionalRegionResult = getFunctionalRegion(vepResult);
				r.variantAttributes.add(new VariantAttribute<>(ATTR_NAME, functionalRegionResult));
			}
	}
	
	
	@Override
	public String[] getCalculatedAttributeNames() {
		return new String[] {ATTR_NAME};
	}

	public static class Result implements JSONSerializable
	{
		public boolean isFunctional;
		public String description;
		@Override
		public JsonValue toJSON() {
			return Json.createObjectBuilder()
			.add("isFunctional", isFunctional)
			.add("description", description)
			.build();
		}
		@Override
		public void fromJSON(JsonValue json) {
			JsonObject obj = json.asJsonObject();
			isFunctional = obj.getBoolean("isFunctional");
			description = obj.getString("description");
		}
	}
	
	private Result getFunctionalRegion(VEPResult r)
	{
		if(r.transcript.gene.equals("CDH1"))
		{
			Result res = new Result();
			res.isFunctional = NMD.get_pHGVS_termination(r.hgvs_p) <= 836;
			if(res.isFunctional)
				res.description = "<a href=\"https://www.ncbi.nlm.nih.gov/pubmed/30311375\">CDH1 gene-specific criteria</a>: " +
                "Truncations in NMD-resistant zone located upstream the most 3′ well-characterized " +
                "pathogenic variant c.2506G>T (p.Glu836Ter). ";
			else
				res.description = "<a href=\"https://www.ncbi.nlm.nih.gov/pubmed/30311375\">CDH1 gene-specific criteria</a>: " + 
				"Truncations in NMD-resistant zone located downstream the most 3′ well-characterized " +
				"pathogenic variant c.2506G>T (p.Glu836Ter).";
			return res;

		}
		
		
		String chrom = r.variant.chr;
		if(chrom.startsWith("chr"))
			chrom = chrom.substring("chr".length());
		int start,end;
		
		if (r.vepConsequence.equals("stop_gained") || r.vepConsequence.equals("frameshift")) {
			if (r.transcript.forwardStrand) {
				start = r.variant.pos - 1;// make it zero-based as in bed file
				end = r.transcript.cdsEnd;
			} else {
				start = r.transcript.cdsStart;
				end = r.variant.pos;
			}
		}
		else
		{
			start = r.variant.pos-1;
			end = r.variant.pos-1 + r.variant.ref.length();
		}
		return getFunctionalRegion(chrom, start, end);
	}

	public Result getFunctionalRegion(String chrom, int start, int end) {
		if(!chrom.startsWith("chr"))
			chrom = "chr"+chrom;
		Result res = new Result();
		List<BedFile.Item> domains = this.domain.data.index.queryOverlapping(chrom, start, end-1);
		List<BedFile.Item> hotspots = this.hotspot.data.index.queryOverlapping(chrom, start, end-1);
		List<BedFile.Item> curatedRegions = this.curatedRegions.data.index.queryOverlapping(chrom, start, end-1);
		
		if(curatedRegions.size()>0)
		{
			res.isFunctional = true;
			res.description = "";
			for(BedFile.Item item : curatedRegions)
				res.description += "Expert curated region: " + item.name + "\n";
		}else if(hotspots.size() > 0)
		{
			res.isFunctional = true;
			res.description = "";
			for(BedFile.Item item : hotspots)
			{
				String[] parts = item.name.split("[|]");
				String missensePLP = parts[3];
				String missenseBLB = parts[4];
				String genomicPosition = parts[0];
				res.description += "Mutation hotspot: <b>" +missensePLP + "</b> pathogenic missense variants and <b>" + missenseBLB + "</b> benign "
				+"missense variant in <b>"+ genomicPosition +"</b>\n";
			}
				
		}
		if(domains.size() > 0)
		{
			//Should check all matches, but in original autopvs1 only one match used ???
			Collections.sort(domains, Comparator.comparing(item->item.start));
			BedFile.Item item = domains.get(0);
			//for(BedFile.Item item : domains)
			{
				String[] parts = item.name.split("[|]");
				String domain_name = parts[0];
				String amino_acids = parts[1];
				String genomic_position = parts[2];
				String tag = parts[3];
				Integer missense_total = Integer.parseInt(parts[4]);
				int missense_PLP = Integer.parseInt(parts[5]);
				int missense_BLB = Integer.parseInt(parts[6]);
				String block_position = parts[7];
				if ((missense_BLB == 0 && missense_PLP >= 5) || (missense_BLB > 0 && missense_PLP / missense_BLB >= 10) )
					res.isFunctional = true;
				if(missense_total == 0)
					res.description += "No ClinVar missense variant is found in <b>"+domain_name+"</b> domain ("+amino_acids+").\n";
				else
				{
					String[] aaParts = amino_acids.split(" ");
					String uniport_id = aaParts[aaParts.length-1];
					String amino_acid = String.join(" ", Arrays.copyOf(aaParts, aaParts.length-1));
			        res.description += "<b>"+missense_PLP+"</b> ClinVar pathogenic missense variant(s) and <b>"+missense_BLB+"</b> benign missense variant(s) "+
			                        "are found in <b>"+domain_name+"</b> domain ("+amino_acid + " <a href=\"https://www.uniprot.org/uniprot/"+uniport_id+"\">"+uniport_id+"</a>).\n";
				}
			}
		}
		if(hotspots.size()==0 && domains.size() == 0)
			res.description += "Neither mutational hotspot nor functional domain is found.\n";
		return res;
	}
}
