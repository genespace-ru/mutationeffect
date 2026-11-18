package ru.biosoft.mutationeffect.mc.mgene;

import java.util.ArrayList;
import java.util.Collections;
import java.util.List;

import ru.biosoft.mutationeffect.data.Interval;

public class IntronModel {
	
	//2-base intervals, exon-intron junction between these bases
	//genomic coordinates (alt chr)
	//when gene on RC strand the coords are relative to RC(alt chr)
	//Not all combinations of donor-acceptor are valid, donor should precede acceptor
	public List<Interval> donorJunctions;
	public List<Interval> acceptorJunctions;
	
	//donor should precede corresponding acceptor, and they both should be inside transcript bounds
	public void cleanInvalid(Interval transcriptBounds)
	{
		//TODO: no donor or no acceptor case not handled properly
			
		Collections.sort(donorJunctions);
		Collections.sort(acceptorJunctions);
		int donorMin = donorJunctions.get(0).from;
		int donorMax = donorJunctions.get(donorJunctions.size()-1).from;
		int acceptorMin = acceptorJunctions.get(0).from;
		int acceptorMax = acceptorJunctions.get(acceptorJunctions.size()-1).from;

		if(donorMax < acceptorMin && donorMin >= transcriptBounds.from && acceptorMax < transcriptBounds.to)
			return;
		
		List<Interval> newDonor = new ArrayList<>();
		List<Interval> newAcceptor = new ArrayList<>();
		for(Interval donor : donorJunctions) {
			if(donor.from < acceptorMax && donor.inside(transcriptBounds))
				newDonor.add(donor);
		}
		for(Interval acceptor : acceptorJunctions) {
			if(acceptor.from > donorMin && acceptor.inside(transcriptBounds))
				newAcceptor.add(acceptor);
		}
		donorJunctions = newDonor;
		acceptorJunctions = newAcceptor;
	}
	
	public List<Interval> generateIntrons()
	{
		List<Interval> result = new ArrayList<>();
		for(Interval donorJunction : donorJunctions)
			for(Interval acceptorJunction : acceptorJunctions)
				if(donorJunction.from < acceptorJunction.from)
					result.add(new Interval(donorJunction.to, acceptorJunction.from));
		return result;
	}
}
