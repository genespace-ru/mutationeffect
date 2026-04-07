package ru.biosoft.mutationeffect.calculators;

import java.nio.charset.StandardCharsets;
import java.util.Arrays;
import java.util.List;
import java.util.regex.Matcher;
import java.util.regex.Pattern;

import javax.json.Json;
import javax.json.JsonObject;
import javax.json.JsonObjectBuilder;
import javax.json.JsonValue;

import ru.biosoft.mutationeffect.AppContext;
import ru.biosoft.mutationeffect.JSONSerializable;
import ru.biosoft.mutationeffect.Variant;
import ru.biosoft.mutationeffect.VariantAttribute;
import ru.biosoft.mutationeffect.VariantAttributeCalculator;
import ru.biosoft.mutationeffect.calculators.DisruptedSpliceSiteCalc.DisruptedSpliceSite;
import ru.biosoft.mutationeffect.data.Data;
import ru.biosoft.mutationeffect.data.Fasta;
import ru.biosoft.mutationeffect.data.Genome;
import ru.biosoft.mutationeffect.data.Interval;
import ru.biosoft.mutationeffect.data.Maxent;

public class CrypticSpliceSiteCalc extends VariantAttributeCalculator {
	
	public static final String ATTR_NAME = "CrypticSpliceSite";
	
	Genome genome;
	Maxent maxent;

	@Override
	public void init(AppContext context) throws Exception {
		require(DisruptedSpliceSiteCalc.ATTR_NAME);
		genome = Data.getData(Genome.class, context);
		maxent = Data.getData(Maxent.class, context);
	}
	
	@Override
	public void calculate(Variant v, Result r) throws Exception {
		for (DisruptedSpliceSite dss : r.getAll(DisruptedSpliceSiteCalc.ATTR_NAME, DisruptedSpliceSite.class)) {
			CrypticSpliceSite css = getCrypticSpliceSite(v, dss);
			dss.crypticSpliceSite = css;
			if (css.exists)
				css.exists = isValidCrypticSpliceSite(dss, css);
			r.variantAttributes.add(new VariantAttribute<>(ATTR_NAME, css));
		}
	}

	@Override
	public String[] getCalculatedAttributeNames() {
		return new String[] {ATTR_NAME};
	}
	

	public static class CrypticSpliceSite implements JSONSerializable
	{
		boolean exists = true;
		int pos;
		byte[] context;
		double maxentscore;
		
		DisruptedSpliceSite dss;
		
		@Override
		public JsonValue toJSON() {
			JsonObjectBuilder builder = Json.createObjectBuilder();
			builder.add("exists", exists);
			if(exists)
			{
				builder.add("pos", pos);
				builder.add("context", new String(context, StandardCharsets.UTF_8));
				builder.add("maxentScore", maxentscore);
			}
			return builder.build();
		}
		@Override
		public void fromJSON(JsonValue json) {
			JsonObject obj = json.asJsonObject();
			exists = obj.getBoolean("exists");
			if(exists)
			{
				pos = obj.getInt("pos");
				context = obj.getString("context").getBytes(StandardCharsets.UTF_8);
				maxentscore = obj.getJsonNumber("maxentScore").doubleValue();
			}
		}
	}

	public CrypticSpliceSite getCrypticSpliceSite(Variant var, DisruptedSpliceSite dss) {
		
		byte[] chrSeq = genome.chromosomes.get(var.chr);
		
		CrypticSpliceSite ss = new CrypticSpliceSite();
		ss.dss = dss;
		//Why we search cryptic splice site in refseq, it should work in altseq???
		//What if cryptic donor splice site found after corresponding acceptor ???
		for (int d = 1; d <= 50; d++)
			for (int o : new int[] { -1, 1 }) {
				ss.pos = dss.refseq_start + o * d;// zero based
				if (dss.type.equals("donor")) {
					ss.context = Arrays.copyOfRange(chrSeq, ss.pos, ss.pos + 9);
					int alt_index = var.pos - ss.pos;
					if (0 < alt_index && alt_index < 9) {//Incorrect check of overlap if variant is deletion???
						// ???incorrect if alt.length != ref.length or alt.length > 1
						String spliceContextAlt = new String(ss.context, 0, alt_index) + var.alt;
						int offset = alt_index + var.alt.length();
						int length = 10 - 2 * var.alt.length() - alt_index;
						if(offset < 0)
							offset = 0;
						if(offset >= ss.context.length)
							offset = ss.context.length-1;
						if(length > ss.context.length - offset)
							length = ss.context.length-offset;
						if(length < 0)
							length = 0;
						spliceContextAlt += new String(ss.context, offset, length);
						ss.context = spliceContextAlt.getBytes();
					}
					if(!dss.transcript.forwardStrand)
						ss.context = Fasta.rc(ss.context);

					DisruptedSpliceSiteCalc.formatDonor(ss.context);
					if (ss.context.length == 9)
						ss.maxentscore = maxent.score5(ss.context);
					if(ss.context.length < 5)
						continue;
					String core = new String(ss.context, 3, 2);
					String refCore = new String(dss.refseq, 3, 2);
					if ((core.equals("GT") || core.equals(refCore)) && ss.maxentscore > 1
							&& (ss.maxentscore > DisruptedSpliceSiteCalc.DONOR_THRESHOLD //should be >= to be in concordance with DisruptedSpliceSiteCalc?
									|| ss.maxentscore / dss.maxentRefScore >= DisruptedSpliceSiteCalc.PERCENT_THRESHOLD)) {
						return ss;
						
						/*
					if((!core.equals("GT") && !core.equals(refCore)) || (ss.maxentscore <= 1)
							||(ss.maxentscore <= DisruptedSpliceSiteCalc.DONOR_THRESHOLD && ss.maxentscore / dss.maxentRefScore < DisruptedSpliceSiteCalc.PERCENT_THRESHOLD ))
							*/
					}
				} else if (dss.type.equals("acceptor")) {
					ss.context = Arrays.copyOfRange(chrSeq, ss.pos, ss.pos + 23);
					int alt_index = var.pos - ss.pos;
					if (0 < alt_index && alt_index < 23) {
						// ???incorrect if alt.length != ref.length or alt.length > 1
						String spliceContextAlt = new String(ss.context, 0, alt_index) + var.alt;
						int offset = alt_index + var.alt.length();
						int length = 24 - 2 * var.alt.length() - alt_index;
						if(offset < 0)
							offset = 0;
						if(offset >= ss.context.length)
							offset = ss.context.length-1;
						if(length > ss.context.length - offset)
							length = ss.context.length-offset;
						if(length < 0)
							length = 0;
						spliceContextAlt += new String(ss.context, offset, length);
						ss.context = spliceContextAlt.getBytes();
					}
					if (!dss.transcript.forwardStrand)
						ss.context = Fasta.rc(ss.context);
					DisruptedSpliceSiteCalc.formatAcceptor(ss.context);
					if (ss.context.length == 23)
						ss.maxentscore = maxent.score3(ss.context);
					if(ss.context.length < 20)
						continue;
					String core = new String(ss.context, 18, 2);
					String refCore = new String(dss.refseq, 18, 2);
					if ((core.equals("AG") || core.equals(refCore)) && ss.maxentscore > 1
							&& (ss.maxentscore > DisruptedSpliceSiteCalc.ACCEPTOR_THRESHOLD
									|| ss.maxentscore / dss.maxentRefScore >= DisruptedSpliceSiteCalc.PERCENT_THRESHOLD)) {
						return ss;
					}
				}
			}
		ss.exists = false;
		return ss;
	}

	public boolean isValidCrypticSpliceSite(DisruptedSpliceSite dss, CrypticSpliceSite css) {
		if (dss.type != null) {
			if (css != null) {
				int exonId = getSkippedExonId(dss);
				exonId--;// make it zero based
				List<Interval> exons = getCrypticCodingExons(css, dss);
				Interval crypticExon = exons.get(exonId);
				if (crypticExon != null && crypticExon.from <= crypticExon.to)
					return true;
			}
		}
		return false;
	}

	Pattern pat1 = Pattern.compile("IVS(\\d+)([+|-])(\\d+)");
	Pattern pat2 = Pattern.compile("EX(\\d+)([+|-])(\\d+)");

	// ???I don't understand how exon skipping occurs
	// This is not such a simple process https://pmc.ncbi.nlm.nih.gov/articles/PMC6060985/
	public int getSkippedExonId(DisruptedSpliceSite dss) {
		// better to save these values during parsing, rather then parse index
		Matcher m1 = pat1.matcher(dss.index);
		Matcher m2 = pat2.matcher(dss.index);
		if (m1.matches()) {
			int intron_id = Integer.parseInt(m1.group(1));// one-based
			if (m1.group(2).charAt(0) == '+')
				return intron_id;
			else
				return intron_id + 1; //is this correct ???
		}
		if (m2.matches()) {
			int exon_id = Integer.parseInt(m2.group(1));// one-based
			return exon_id;
		} else
			return 0;

	}
	
	public List<Interval> getCrypticCodingExons(CrypticSpliceSite css, DisruptedSpliceSite dss) {
		List<Interval> codingExons = dss.transcript.getCodingExons();
		int exonId = getSkippedExonId(dss);// Skipped and changed exon are the same???
		exonId--;// make it zero based
		if (codingExons.get(exonId) == null)// skipped exon is non-coding
			return codingExons;
		if ((dss.transcript.forwardStrand && dss.type.equals("donor"))
				|| (!dss.transcript.forwardStrand && dss.type.equals("acceptor")))
			codingExons.get(exonId).to = css.pos + 3 - 1;
		else if (dss.type.equals("acceptor"))
			codingExons.get(exonId).from = css.pos + 20;
		else
			codingExons.get(exonId).from = css.pos + 6;
		return codingExons;
	}
}
