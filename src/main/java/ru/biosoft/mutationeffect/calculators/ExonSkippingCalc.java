package ru.biosoft.mutationeffect.calculators;

import java.util.regex.Matcher;
import java.util.regex.Pattern;

import javax.json.Json;
import javax.json.JsonObjectBuilder;
import javax.json.JsonValue;

import ru.biosoft.mutationeffect.AppContext;
import ru.biosoft.mutationeffect.JSONSerializable;
import ru.biosoft.mutationeffect.Variant;
import ru.biosoft.mutationeffect.VariantAttribute;
import ru.biosoft.mutationeffect.VariantAttributeCalculator;
import ru.biosoft.mutationeffect.calculators.CrypticSpliceSiteCalc.CrypticSpliceSite;
import ru.biosoft.mutationeffect.calculators.DisruptedSpliceSiteCalc.DisruptedSpliceSite;
import ru.biosoft.mutationeffect.data.Transcript;

public class ExonSkippingCalc extends VariantAttributeCalculator {
	public static final String ATTR_NAME = "ExonSkipping";

	@Override
	public void init(AppContext context) throws Exception {
		require(DisruptedSpliceSiteCalc.ATTR_NAME);
		require(CrypticSpliceSiteCalc.ATTR_NAME);
	}
	
	public static class ExonSkipping implements JSONSerializable
	{
		boolean occurs=false;
		int skippedExonId=-1;//one based
		int skippedCodingLength=0;
		DisruptedSpliceSite dss;
		
		@Override
		public JsonValue toJSON() {
			JsonObjectBuilder builder = Json.createObjectBuilder()
					.add("occurs", occurs);
			if(occurs)
				builder
					.add("skippedExonId", skippedExonId)
					.add("skippedCodingLength", skippedCodingLength);
			return builder.build();
		}
		
	}
	
	@Override
	public void calculate(Variant v, Result r) throws Exception {
		for (CrypticSpliceSite css : r.getAll(CrypticSpliceSiteCalc.ATTR_NAME, CrypticSpliceSite.class)) {
			DisruptedSpliceSite dss = css.dss;
			ExonSkipping exonSkipping = new ExonSkipping();
			dss.exonSkipping = exonSkipping;
			// Why we assume that absence of splice site leads to exon skipping? what if
			// intron retention???
			exonSkipping.occurs = dss.isDisrupted && !css.exists;
			exonSkipping.skippedExonId = getSkippedExonId(dss);
			exonSkipping.skippedCodingLength = getSkippedCodingLength(dss.transcript, exonSkipping.skippedExonId);
			exonSkipping.dss = dss;
			r.variantAttributes.add(new VariantAttribute<>(ATTR_NAME, exonSkipping));
		}
	}
	
	
	@Override
	public String[] getCalculatedAttributeNames() {
		return new String[] {ATTR_NAME};
	}
	
	Pattern pat1 = Pattern.compile("IVS(\\d+)([+|-])(\\d+)");
	Pattern pat2 = Pattern.compile("EX(\\d+)([+|-])(\\d+)");

	// ???I don't understand how exon skipping occurs
	// This is not such a simple process https://pmc.ncbi.nlm.nih.gov/articles/PMC6060985/
	//Return 1-based exon id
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
			throw new AssertionError();

	}
	
	private int getSkippedCodingLength(Transcript transcript, int skippedExonId) {
		if(!transcript.isCoding())
			return 0;
		return transcript.getCDSSizes().get(skippedExonId-1);
	}

}
