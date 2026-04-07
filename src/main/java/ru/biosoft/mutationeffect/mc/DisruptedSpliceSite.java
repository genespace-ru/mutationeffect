package ru.biosoft.mutationeffect.mc;

import javax.json.Json;
import javax.json.JsonObjectBuilder;
import javax.json.JsonValue;

import ru.biosoft.mutationeffect.JSONSerializable;
import ru.biosoft.mutationeffect.data.Interval;

public class DisruptedSpliceSite extends DisruptedSite implements JSONSerializable {
		public double maxentFoldChange = 1;
		public double maxentAltScore = -1;
		public double maxentRefScore = -1;
		
		public byte[] refseqMotif;
		
		public byte[] altseqMotif;
		
		public static final String TYPE_DONOR = "donor";
		public static final String TYPE_ACCEPTOR = "acceptor";
		public String type;
		
		@Override
		public JsonValue toJSON() {
			JsonObjectBuilder builder = Json.createObjectBuilder()
				.add("isDistupted", isDisrupted)
				.add("maxentFoldChange", maxentFoldChange)
				.add("maxentRefScore", maxentRefScore)
				.add("maxentAltScore", maxentAltScore)
				.add("type", type);
			if(refseqMotif != null)
				builder.add("refseq", new String(refseqMotif));
			if(altseqMotif != null)
				builder.add("altseq", new String(altseqMotif));
			return builder.build();
		}


	}